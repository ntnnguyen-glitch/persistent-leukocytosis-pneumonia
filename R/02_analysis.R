# All analyses. Reads the private extracts, writes aggregate results only.
# Usage: Rscript R/02_analysis.R <private dir> <results dir>
suppressPackageStartupMessages({library(sandwich); library(survival); library(cmprsk); library(mice)})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript R/02_analysis.R <private dir> <results dir>")
priv <- args[1]; out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(20261130)
SOURCES <- c("mimic", "eicu")
Z <- qnorm(0.975)
CORE <- c("decade", "male", "logw", "hb1", "logcr", "logbun", "hr10", "rr5", "sat")
LANDMARK <- 2880

prepare <- function(src) {
  obj <- readRDS(file.path(priv, paste0(src, "_extract.rds")))
  d <- obj$data
  d <- d[order(d$id, method = "radix"), ]
  stopifnot(all(d$dur > LANDMARK), all(d$obs > LANDMARK))
  d$cluster <- if (src == "mimic") d$pid else d$site
  d$x <- ifelse(is.na(d$wbc2), NA, as.integer(d$wbc2 > 12))
  d$logw <- log(d$wbc1); d$logcr <- log(d$cr1); d$logbun <- log(d$bun1)
  d$decade <- d$age / 10; d$hr10 <- d$hr / 10; d$rr5 <- d$rr / 5
  # Death within 7 x 24 h after the landmark; unknown timing of a hospital death is left missing.
  d$early <- ifelse(d$y == 0, 0, ifelse(is.na(d$death), NA, as.integer(d$death <= LANDMARK + 10080)))
  d$interval <- (d$t2 - d$t1) / 60
  # ICU death recorded although the hospital record says alive: ICU outcome unknown.
  d$icu_conflict <- !is.na(d$icudied) & d$icudied == 1 & d$y == 0
  d$icudied[d$icu_conflict] <- NA
  # Follow-up from the landmark, in days.
  d$fu <- (d$obs - LANDMARK) / 1440
  # Severity variables (first 24 h). S/F uses the highest charted FiO2, or 21% when none was charted.
  d$fio2_obs <- as.integer(!is.na(d$fio2max1))
  d$sf <- d$sat / (ifelse(is.na(d$fio2max1), 21, d$fio2max1) / 100)
  d$loglac <- log(d$lac1)
  d$temp <- d$tmax1
  d$cap_like <- if (src == "mimic") as.integer(d$narrow2_dx == 1 & !is.na(d$abx1) & d$abx1 == 1) else d$cap_str
  d$site_meds <- if (src == "eicu") as.integer(d$site %in% unique(d$site[!is.na(d$med_any)])) else 1L
  attr(d, "flow") <- obj$flow
  d
}

# Logistic model with cluster-robust variance (HC1 with cluster adjustment) and
# g-computation of standardized risks for exposure x = 0 and x = 1 (delta method).
fit_model <- function(d, outcome, cov, src, analysis, fixed = FALSE, group = "") {
  vars <- unique(c("x", outcome, "cluster", cov, if (fixed) "site"))
  v <- d[complete.cases(d[, vars]), ]
  rhs <- c("x", cov, if (fixed) "factor(site)")
  f <- glm(reformulate(rhs, response = outcome), family = binomial(), data = v,
           control = glm.control(epsilon = 1e-10, maxit = 100))
  if (!f$converged || anyNA(coef(f))) stop("Model not estimable: ", src, " ", analysis)
  V <- vcovCL(f, cluster = v$cluster, type = "HC1", cadjust = TRUE)
  b <- coef(f); se <- sqrt(V["x", "x"])
  X <- model.matrix(f)
  rg <- lapply(0:1, function(a) {
    Xa <- X; Xa[, "x"] <- a
    p <- plogis(drop(Xa %*% b))
    list(r = mean(p), g = colMeans(Xa * (p * (1 - p))))
  })
  r0 <- rg[[1]]$r; r1 <- rg[[2]]$r
  g_rd <- rg[[2]]$g - rg[[1]]$g; g_rr <- rg[[2]]$g / r1 - rg[[1]]$g / r0
  sd_rd <- sqrt(drop(t(g_rd) %*% V %*% g_rd)); sd_rr <- sqrt(drop(t(g_rr) %*% V %*% g_rr))
  y <- v[[outcome]]
  data.frame(source = src, analysis = analysis, group = group, outcome = outcome, n = nrow(v), events = sum(y),
    clusters = length(unique(v$cluster)), n0 = sum(v$x == 0), n1 = sum(v$x == 1),
    e0 = sum(y[v$x == 0]), e1 = sum(y[v$x == 1]),
    OR = exp(b[["x"]]), OR_lo = exp(b[["x"]] - Z * se), OR_hi = exp(b[["x"]] + Z * se), OR_p = 2 * pnorm(-abs(b[["x"]] / se)),
    risk0 = r0, risk1 = r1,
    RD = 100 * (r1 - r0), RD_lo = 100 * (r1 - r0 - Z * sd_rd), RD_hi = 100 * (r1 - r0 + Z * sd_rd),
    RD_p = 2 * pnorm(-abs((r1 - r0) / sd_rd)),
    RR = r1 / r0, RR_lo = exp(log(r1 / r0) - Z * sd_rr), RR_hi = exp(log(r1 / r0) + Z * sd_rr),
    RR_p = 2 * pnorm(-abs(log(r1 / r0) / sd_rr)), row.names = NULL)
}

# Standardized risks for each level of a categorical exposure.
std_levels <- function(d, var, cov, ref, outcome = "y") {
  v <- d[complete.cases(d[, c(var, outcome, "cluster", cov)]), ]
  v[[var]] <- relevel(factor(v[[var]]), ref = ref)
  f <- glm(reformulate(c(var, cov), response = outcome), family = binomial(), data = v,
           control = glm.control(epsilon = 1e-10, maxit = 100))
  V <- vcovCL(f, cluster = v$cluster, type = "HC1", cadjust = TRUE)
  b <- coef(f); tt <- delete.response(terms(f))
  levs <- levels(v[[var]])
  res <- lapply(levs, function(l) {
    nd <- v; nd[[var]] <- factor(l, levels = levs)
    Xa <- model.matrix(tt, nd, xlev = f$xlevels)
    p <- plogis(drop(Xa %*% b))
    list(r = mean(p), g = colMeans(Xa * (p * (1 - p))))
  })
  out <- do.call(rbind, lapply(seq_along(levs), function(i) {
    r <- res[[i]]$r; g <- res[[i]]$g; sd <- sqrt(drop(t(g) %*% V %*% g))
    term <- paste0(var, levs[i])
    or <- if (term %in% names(b)) {
      se <- sqrt(V[term, term]); c(exp(b[[term]] + c(0, -1, 1) * Z * se), 2 * pnorm(-abs(b[[term]] / se)))
    } else c(1, NA, NA, NA)
    data.frame(level = levs[i], n = sum(v[[var]] == levs[i]), events = sum(v[[outcome]][v[[var]] == levs[i]]),
               risk = r, risk_lo = r - Z * sd, risk_hi = r + Z * sd,
               OR = or[1], OR_lo = or[2], OR_hi = or[3], OR_p = or[4])
  }))
  others <- grep(paste0("^", var), names(b), value = TRUE)
  W <- drop(t(b[others]) %*% solve(V[others, others]) %*% b[others])
  attr(out, "p_overall") <- pchisq(W, df = length(others), lower.tail = FALSE)
  out
}

# Effect modification: product term with a binary modifier; stratum-specific ORs.
modifier <- function(d, mod, labels, src) {
  v <- d[complete.cases(d[, c("x", "y", "cluster", CORE, mod)]), ]
  v$m <- v[[mod]]
  cov <- setdiff(CORE, mod)
  f <- glm(reformulate(c("x * m", cov), response = "y"), family = binomial(), data = v,
           control = glm.control(epsilon = 1e-10, maxit = 100))
  V <- vcovCL(f, cluster = v$cluster, type = "HC1", cadjust = TRUE); b <- coef(f)
  do.call(rbind, lapply(0:1, function(k) {
    L <- setNames(rep(0, length(b)), names(b)); L["x"] <- 1; if (k == 1) L["x:m"] <- 1
    est <- sum(L * b); se <- sqrt(drop(t(L) %*% V %*% L)); s <- v[v$m == k, ]
    data.frame(source = src, modifier = mod, level = labels[k + 1], n = nrow(s), events = sum(s$y),
               risk0 = mean(s$y[s$x == 0]), risk1 = mean(s$y[s$x == 1]),
               OR = exp(est), OR_lo = exp(est - Z * se), OR_hi = exp(est + Z * se),
               p_int = 2 * pnorm(-abs(b[["x:m"]] / sqrt(V["x:m", "x:m"]))))
  }))
}

# Multiple imputation of missing covariates (exposure and outcome are never imputed).
mi_fit <- function(d, src, m = 20, extra = character(0), label = "multiple_imputation") {
  v <- d[!is.na(d$x), unique(c("x", "y", "cluster", "decade", "male", "logw", "hb1", "logcr", "logbun", "hr10", "rr5", "sat",
                        "map1", "plt1", extra))]
  v$cluster <- as.character(v$cluster)
  pred <- make.predictorMatrix(v); pred[, "cluster"] <- 0; pred["cluster", ] <- 0
  meth <- make.method(v); meth["cluster"] <- ""
  imp <- mice(v, m = m, method = meth, predictorMatrix = pred, seed = 20261130, printFlag = FALSE)
  est <- lapply(seq_len(m), function(i) {
    r <- fit_model(complete(imp, i), "y", c(CORE, extra), src, "mi")
    se_or <- (log(r$OR_hi) - log(r$OR_lo)) / (2 * Z); se_rd <- (r$RD_hi - r$RD_lo) / (2 * Z)
    c(b = log(r$OR), vb = se_or^2, rd = r$RD, vrd = se_rd^2)
  })
  e <- do.call(rbind, est)
  pool <- function(q, u) {
    qb <- mean(q); w <- mean(u); bv <- var(q); tv <- w + (1 + 1 / m) * bv
    rr <- (1 + 1 / m) * bv / w; df <- (m - 1) * (1 + 1 / rr)^2
    c(est = qb, se = sqrt(tv), df = df)
  }
  pb <- pool(e[, "b"], e[, "vb"]); pr <- pool(e[, "rd"], e[, "vrd"])
  tq <- qt(0.975, pb[["df"]]); tr <- qt(0.975, pr[["df"]])
  data.frame(source = src, analysis = label, group = "", outcome = "y", n = nrow(v), events = sum(v$y),
    OR = exp(pb[["est"]]), OR_lo = exp(pb[["est"]] - tq * pb[["se"]]), OR_hi = exp(pb[["est"]] + tq * pb[["se"]]),
    OR_p = 2 * pt(-abs(pb[["est"]] / pb[["se"]]), pb[["df"]]),
    RD = pr[["est"]], RD_lo = pr[["est"]] - tr * pr[["se"]], RD_hi = pr[["est"]] + tr * pr[["se"]],
    RD_p = 2 * pt(-abs(pr[["est"]] / pr[["se"]]), pr[["df"]]),
    missing_cases = sum(!complete.cases(v[, c(CORE, extra)])))
}

effects <- list(); flows <- list(); base_rows <- list(); missing <- list(); dose <- list(); traj <- list()
subg <- list(); cif <- list(); cox <- list(); cont <- list(); mi <- list(); evals <- list(); cohorts <- list()
sev_mi <- list(); traj_thr <- list(); curves_sp <- list()
add <- function(r) effects[[length(effects) + 1]] <<- r

# Primary association in both databases first.
frames <- lapply(setNames(SOURCES, SOURCES), prepare)
cases <- lapply(frames, function(d) {
  e <- d[!is.na(d$wbc1) & d$wbc1 > 12, ]
  e[complete.cases(e[, c(CORE, "x", "cluster", "y")]), ]
})
for (s in SOURCES) add(fit_model(cases[[s]], "y", CORE, s, "primary"))
primary <- do.call(rbind, effects)
write.csv(primary, file.path(out, "primary.csv"), row.names = FALSE)
continue <- all(primary$OR_lo > 1)
cat("Primary criterion (lower 95% limit of the adjusted OR above 1 in both databases):", continue, "\n")
if (!continue) { cat("Stopping after the primary analysis.\n"); quit(save = "no") }

EXT <- c("steroid", "heme", "map1", "plt1")
SEV <- c("temp", "sf", "loglac", "gcs1", "abx1", "icu_surg")

# Restricted cubic spline basis (Harrell), knots at the 5th, 35th, 65th and 95th percentiles.
rcs_basis <- function(x, k) {
  nk <- length(k); out <- cbind(x)
  den <- (k[nk] - k[1])^2
  for (j in 1:(nk - 2)) {
    out <- cbind(out, (pmax(x - k[j], 0)^3 - pmax(x - k[nk - 1], 0)^3 * (k[nk] - k[j]) / (k[nk] - k[nk - 1]) +
                       pmax(x - k[nk], 0)^3 * (k[nk - 1] - k[j]) / (k[nk] - k[nk - 1])) / den)
  }
  colnames(out) <- paste0("s", seq_len(ncol(out))); out
}
# Standardized risk across a grid of a continuous exposure, with the primary covariates.
spline_curve <- function(d, var, src, grid_q = c(0.05, 0.95)) {
  v <- d[complete.cases(d[, c(var, "y", "cluster", CORE)]), ]
  k <- quantile(v[[var]], c(0.05, 0.35, 0.65, 0.95))
  B <- rcs_basis(v[[var]], k); v <- cbind(v, B)
  f <- glm(reformulate(c(colnames(B), CORE), response = "y"), family = binomial(), data = v)
  V <- vcovCL(f, cluster = v$cluster, type = "HC1", cadjust = TRUE); b <- coef(f)
  nl <- colnames(B)[-1]
  p_nl <- pchisq(drop(t(b[nl]) %*% solve(V[nl, nl]) %*% b[nl]), length(nl), lower.tail = FALSE)
  p_all <- pchisq(drop(t(b[colnames(B)]) %*% solve(V[colnames(B), colnames(B)]) %*% b[colnames(B)]), ncol(B), lower.tail = FALSE)
  grid <- seq(quantile(v[[var]], grid_q[1]), quantile(v[[var]], grid_q[2]), length.out = 60)
  X <- model.matrix(f)
  cur <- do.call(rbind, lapply(grid, function(g) {
    Xa <- X; Bg <- rcs_basis(rep(g, nrow(X)), k); Xa[, colnames(B)] <- Bg
    p <- plogis(drop(Xa %*% b)); gr <- colMeans(Xa * (p * (1 - p))); sd <- sqrt(drop(t(gr) %*% V %*% gr))
    data.frame(x = g, risk = mean(p), lo = mean(p) - Z * sd, hi = mean(p) + Z * sd)
  }))
  cur$source <- src; cur$var <- var; cur$p_nonlinear <- p_nl; cur$p_overall <- p_all; cur
}
for (s in SOURCES) {
  d <- frames[[s]]; c0 <- cases[[s]]
  elig <- d[!is.na(d$wbc1) & d$wbc1 > 12, ]
  fl <- attr(d, "flow")
  flows[[s]] <- data.frame(source = s, total = fl$total, at24 = fl$at24, at48 = fl$at48,
    wbc1 = sum(!is.na(d$wbc1)), wbc1_low = sum(!is.na(d$wbc1) & d$wbc1 <= 12), high = nrow(elig),
    no_wbc2 = sum(is.na(elig$wbc2)), paired = sum(!is.na(elig$wbc2)),
    missing_cov = sum(!is.na(elig$wbc2)) - nrow(c0), usable = nrow(c0),
    resolved = sum(c0$x == 0), persistent = sum(c0$x == 1), deaths0 = sum(c0$y[c0$x == 0]), deaths1 = sum(c0$y[c0$x == 1]),
    hospitals = length(unique(c0$site)), patients = length(unique(c0$pid)), icu_conflicts = sum(c0$icu_conflict),
    early_unknown = sum(is.na(c0$early)))
  for (k in c(CORE, "x", EXT, "temp", "lac1", "gcs1", "abx1", "fio2max1")) missing[[length(missing) + 1]] <- data.frame(source = s, variable = k,
    denominator = nrow(elig), missing = sum(is.na(elig[[k]])))
  for (g in c(TRUE, FALSE)) {
    sub <- elig[!is.na(elig$wbc2) == g, ]
    missing[[length(missing) + 1]] <- data.frame(source = s, variable = if (g) "remeasured" else "not_remeasured",
      denominator = nrow(sub), missing = NA, deaths = sum(sub$y), age_median = median(sub$age),
      wbc1_median = median(sub$wbc1), imv1 = sum(sub$imv1, na.rm = TRUE), vaso1 = sum(sub$vaso1, na.rm = TRUE))
  }
  cohorts[[s]] <- c0

  # Confounding control sequence.
  add(fit_model(c0, "y", character(0), s, "crude"))
  add(fit_model(c0, "y", c("decade", "male", "logw"), s, "demographic"))
  add(fit_model(c0, "y", c(CORE, "imv1", "vaso1"), s, "organ_support"))
  add(fit_model(c0, "y", c(CORE, "copd", "chf", "dm", "ckd"), s, "chronic"))
  add(fit_model(c0[complete.cases(c0[, EXT]), ], "y", CORE, s, "extended_reference"))
  add(fit_model(c0, "y", c(CORE, EXT), s, "extended"))
  add(fit_model(c0, "y", c(CORE, EXT, "imv1", "vaso1", "copd", "chf", "dm", "ckd"), s, "full"))
  add(fit_model(c0[complete.cases(c0[, SEV]), ], "y", CORE, s, "severity_reference"))
  add(fit_model(c0, "y", c(CORE, SEV), s, "severity_cc"))
  sev_mi[[s]] <- mi_fit(c0, s, extra = SEV, label = "severity_mi")
  # Secondary outcomes.
  for (o in c("icudied", "early")) add(fit_model(c0, o, CORE, s, "secondary"))
  # Sensitivity analyses.
  subsets <- list(
    admission_pneumonia = list(c0[c0$narrow == 1, ], CORE),
    normal_reference = list(c0[c0$wbc2 >= 4, ], CORE),
    medication_sample = list(c0[!is.na(c0$steroid) & c0$wbc2 >= 4, ], CORE),
    steroid_adjusted = list(c0[!is.na(c0$steroid) & c0$wbc2 >= 4, ], c(CORE, "steroid")),
    steroid_free = list(c0[!is.na(c0$steroid) & c0$steroid == 0, ], CORE),
    heme_excluded = list(c0[c0$heme == 0, ], CORE),
    cap_like = list(c0[c0$cap_like == 1, ], CORE),
    medical_icu = list(c0[c0$icu_surg == 0, ], CORE),
    sampling_interval = list(c0[!is.na(c0$interval) & c0$interval >= 18 & c0$interval <= 30, ], CORE))
  for (k in names(subsets)) add(fit_model(subsets[[k]][[1]], "y", subsets[[k]][[2]], s, k))
  if (s == "eicu") {
    add(fit_model(c0[!c0$icu_conflict, ], "y", CORE, s, "discordance_excluded"))
    rc <- c0; rc$y[rc$icu_conflict] <- 1
    add(fit_model(rc, "y", CORE, s, "discordance_as_death"))
    keep <- names(which(tapply(c0$y, c0$site, function(z) length(unique(z)) == 2) &
                        tapply(c0$x, c0$site, function(z) length(unique(z)) == 2)))
    sub <- c0[c0$site %in% keep, ]
    add(fit_model(sub, "y", CORE, s, "site_reference"))
    add(fit_model(sub, "y", CORE, s, "site_intercepts", fixed = TRUE))
  }
  mi[[s]] <- mi_fit(elig, s)
  # Day-1 window including the 6 h before ICU admission.
  ex <- d[!is.na(d$wbc1_ext) & d$wbc1_ext > 12, ]; ex$logw <- log(ex$wbc1_ext)
  ex <- ex[complete.cases(ex[, c(CORE, "x", "cluster", "y")]), ]
  add(fit_model(ex, "y", CORE, s, "day1_window_ext"))
  if (s == "eicu") {
    for (g in 1:0) {
      z <- c0[c0$site_meds == g, ]
      add(fit_model(z, "y", CORE, s, if (g == 1) "meds_hospitals" else "no_meds_hospitals"))
    }
    medcmp <- do.call(rbind, lapply(1:0, function(g) { z <- c0[c0$site_meds == g, ]
      data.frame(group = if (g == 1) "with" else "without", hospitals = length(unique(z$site)), n = nrow(z), deaths = sum(z$y),
                 age = median(z$age), wbc1 = median(z$wbc1), persistent = mean(z$x), imv1 = mean(z$imv1), vaso1 = mean(z$vaso1)) }))
    write.csv(medcmp, file.path(out, "eicu_medication_hospitals.csv"), row.names = FALSE)
  }

  # Exposure gradient: day-2 WBC category and direction of change.
  g <- c0[c0$wbc2 >= 4, ]
  g$cat <- cut(g$wbc2, c(4, 12, 16, 20, Inf), right = TRUE, include.lowest = TRUE,
               labels = c("4-12", ">12-16", ">16-20", ">20"))
  dd <- std_levels(g, "cat", CORE, "4-12"); dd$source <- s; dd$p_overall <- attr(dd, "p_overall"); dose[[s]] <- dd
  t0 <- c0
  t0$traj <- ifelse(t0$x == 0, "resolved", ifelse(t0$wbc2 < t0$wbc1, "persistent_falling", "persistent_not_falling"))
  tr <- std_levels(t0, "traj", CORE, "resolved"); tr$source <- s; tr$p_overall <- attr(tr, "p_overall")
  # Direct contrast of the two persistent patterns.
  pp <- t0[t0$x == 1, ]; pp$x <- as.integer(pp$traj == "persistent_not_falling")
  pr <- fit_model(pp, "y", CORE, s, "not_falling_vs_falling"); tr$p_nf_vs_f <- pr$OR_p
  tr$OR_nf_vs_f <- pr$OR; tr$OR_nf_vs_f_lo <- pr$OR_lo; tr$OR_nf_vs_f_hi <- pr$OR_hi
  traj[[s]] <- tr
  for (pc in c(10, 20)) {
    t1 <- c0
    t1$traj <- ifelse(t1$x == 0, "resolved", ifelse(t1$wbc2 <= (1 - pc / 100) * t1$wbc1, "persistent_falling", "persistent_not_falling"))
    tt <- std_levels(t1, "traj", CORE, "resolved"); tt$source <- s; tt$threshold <- pc; tt$p_overall <- attr(tt, "p_overall")
    traj_thr[[length(traj_thr) + 1]] <- tt
  }
  c0$ratio <- c0$wbc2 / c0$wbc1
  curves_sp[[length(curves_sp) + 1]] <- spline_curve(c0, "wbc2", s)
  curves_sp[[length(curves_sp) + 1]] <- spline_curve(c0, "ratio", s)
  # Continuous day-2 WBC (per 5 x 10^9/L) given the day-1 value.
  cc <- c0; cc$w2_5 <- cc$wbc2 / 5
  fcont <- glm(reformulate(c("w2_5", CORE), response = "y"), family = binomial(), data = cc)
  Vc <- vcovCL(fcont, cluster = cc$cluster, type = "HC1", cadjust = TRUE); sec <- sqrt(Vc["w2_5", "w2_5"])
  cont[[s]] <- data.frame(source = s, OR = exp(coef(fcont)[["w2_5"]]), OR_lo = exp(coef(fcont)[["w2_5"]] - Z * sec),
                          OR_hi = exp(coef(fcont)[["w2_5"]] + Z * sec), p = 2 * pnorm(-abs(coef(fcont)[["w2_5"]] / sec)))

  # Effect modification.
  c0$old <- as.integer(c0$age >= 65); c0$w1high <- as.integer(c0$wbc1 > 20)
  c0$steroid_m <- c0$steroid
  mods <- list(old = c("<65 years", ">=65 years"), male = c("Female", "Male"), w1high = c("Day-1 WBC 12-20", "Day-1 WBC >20"),
               imv1 = c("No IMV day 1", "IMV day 1"), vaso1 = c("No vasopressor day 1", "Vasopressor day 1"),
               steroid_m = c("No corticosteroid order", "Corticosteroid order"))
  subg[[s]] <- do.call(rbind, lapply(names(mods), function(m) modifier(c0, m, mods[[m]], s)))

  # Time to in-hospital death from the landmark, discharge alive as a competing event.
  ft <- pmin(c0$fu, 30); st <- ifelse(c0$fu > 30, 0, ifelse(c0$y == 1, 1, 2))
  ci <- cuminc(ft, st, group = c0$x)
  tp <- timepoints(ci, c(7, 14, 21, 28, 30))
  grid <- seq(0, 30, by = 0.25)
  curves <- do.call(rbind, lapply(0:1, function(k) {
    nm <- paste(k, 1); e <- ci[[nm]]
    est <- approx(e$time, e$est, xout = grid, method = "constant", rule = 2, f = 0, ties = max)$y
    vv <- approx(e$time, e$var, xout = grid, method = "constant", rule = 2, f = 0, ties = function(z) z[length(z)])$y
    data.frame(source = s, x = k, day = grid, cif = est, lo = pmax(0, est - Z * sqrt(vv)), hi = pmin(1, est + Z * sqrt(vv)))
  }))
  cif[[s]] <- list(curves = curves, gray_p = ci$Tests["1", "pv"], at30 = tp$est[c("0 1", "1 1"), "30"],
                   var30 = tp$var[c("0 1", "1 1"), "30"])
  cfit <- coxph(reformulate(c("x", CORE), response = "Surv(fu, y)"), data = c0, cluster = cluster)
  sm <- summary(cfit)$coefficients
  cox[[s]] <- data.frame(source = s, HR = exp(sm["x", "coef"]), HR_lo = exp(sm["x", "coef"] - Z * sm["x", "robust se"]),
                         HR_hi = exp(sm["x", "coef"] + Z * sm["x", "robust se"]), p = sm["x", "Pr(>|z|)"])

  # Baseline characteristics by exposure group.
  vars <- c("age", "male", "wbc1", "wbc2", "interval", "hb1", "plt1", "cr1", "bun1", "hr", "rr", "sat", "map1",
            "temp", "sf", "lac1", "gcs1", "abx1", "icu_surg",
            "imv1", "vaso1", "steroid", "heme", "copd", "chf", "dm", "ckd", "narrow", "y", "icudied", "early", "fu")
  bin <- c("male", "imv1", "vaso1", "steroid", "heme", "copd", "chf", "dm", "ckd", "narrow", "y", "icudied", "early", "abx1", "icu_surg")
  for (k in vars) {
    a <- lapply(0:1, function(i) c0[[k]][c0$x == i & !is.na(c0[[k]])])
    isb <- k %in% bin
    p <- if (isb) suppressWarnings(chisq.test(table(c0$x, c0[[k]]))$p.value) else wilcox.test(a[[1]], a[[2]])$p.value
    mm <- sapply(a, mean); vv <- if (isb) mm * (1 - mm) else sapply(a, var)
    base_rows[[length(base_rows) + 1]] <- data.frame(source = s, variable = k, binary = isb,
      n0 = length(a[[1]]), n1 = length(a[[2]]), miss0 = sum(c0$x == 0) - length(a[[1]]), miss1 = sum(c0$x == 1) - length(a[[2]]),
      med0 = median(a[[1]]), q1_0 = quantile(a[[1]], .25), q3_0 = quantile(a[[1]], .75),
      med1 = median(a[[2]]), q1_1 = quantile(a[[2]], .25), q3_1 = quantile(a[[2]], .75),
      sum0 = if (isb) sum(a[[1]]) else NA, sum1 = if (isb) sum(a[[2]]) else NA,
      smd = (mm[2] - mm[1]) / sqrt(mean(vv)), p = p, row.names = NULL)
  }
}

res <- do.call(rbind, lapply(effects, function(r) r[, names(effects[[1]])]))
# Holm adjustment across the two secondary outcomes within each database.
res$holm <- NA_real_
for (s in SOURCES) {
  i <- which(res$source == s & res$analysis == "secondary")
  res$holm[i] <- p.adjust(res$OR_p[i], "holm")
}
prim <- res[res$analysis == "primary", ]
ev <- do.call(rbind, lapply(SOURCES, function(s) {
  r <- prim[prim$source == s, ]
  e <- EValue::evalues.RR(r$RR, r$RR_lo, r$RR_hi)
  data.frame(source = s, RR = r$RR, evalue = e["E-values", "point"], evalue_lo = e["E-values", "lower"])
}))
write.csv(res, file.path(out, "estimates.csv"), row.names = FALSE)
write.csv(do.call(rbind, flows), file.path(out, "flow.csv"), row.names = FALSE)
write.csv(do.call(rbind, base_rows), file.path(out, "baseline.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(missing, function(z) { for (k in c("deaths", "age_median", "wbc1_median", "imv1", "vaso1"))
  if (is.null(z[[k]])) z[[k]] <- NA; z })), file.path(out, "missingness.csv"), row.names = FALSE)
write.csv(do.call(rbind, dose), file.path(out, "dose_categories.csv"), row.names = FALSE)
write.csv(do.call(rbind, traj), file.path(out, "trajectory.csv"), row.names = FALSE)
write.csv(do.call(rbind, cont), file.path(out, "continuous.csv"), row.names = FALSE)
write.csv(do.call(rbind, subg), file.path(out, "subgroups.csv"), row.names = FALSE)
write.csv(do.call(rbind, c(mi, sev_mi)), file.path(out, "multiple_imputation.csv"), row.names = FALSE)
write.csv(do.call(rbind, traj_thr), file.path(out, "trajectory_thresholds.csv"), row.names = FALSE)
write.csv(do.call(rbind, curves_sp), file.path(out, "spline_curves.csv"), row.names = FALSE)
write.csv(do.call(rbind, cox), file.path(out, "cause_specific_cox.csv"), row.names = FALSE)
write.csv(ev, file.path(out, "evalue.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(cif, `[[`, "curves")), file.path(out, "cif_curves.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(SOURCES, function(s) data.frame(source = s, gray_p = cif[[s]]$gray_p,
  cif30_0 = cif[[s]]$at30[1], cif30_1 = cif[[s]]$at30[2], se30_0 = sqrt(cif[[s]]$var30[1]), se30_1 = sqrt(cif[[s]]$var30[2])))),
  file.path(out, "cif_summary.csv"), row.names = FALSE)
writeLines(c(R.version.string, vapply(c("sandwich", "survival", "cmprsk", "mice", "EValue", "duckdb"),
  function(p) paste(p, as.character(packageVersion(p))), "")), file.path(out, "session.txt"))
cat("Analyses complete:", nrow(res), "model rows\n")
