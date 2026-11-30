# Tables from the aggregate results. Sourced by run_all.R (writes tables.docx) and usable on its own:
# Rscript R/03_tables.R <results dir>
suppressPackageStartupMessages({library(flextable); library(officer)})
TFONT <- "Times New Roman"
rdr <- function(dir, f) read.csv(file.path(dir, f), stringsAsFactors = FALSE)
f1 <- function(x, d = 1) formatC(x, format = "f", digits = d)
f2 <- function(x) formatC(x, format = "f", digits = 2)
fn <- function(x) formatC(x, format = "d", big.mark = ",")
pv <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3)))
ci <- function(e, l, h, d = 2) sprintf("%s (%s\u2013%s)", f1(e, d), f1(l, d), f1(h, d))
DBL <- c(mimic = "MIMIC-IV", eicu = "eICU-CRD")

style_ft <- function(ft, size = 8) {
  ft <- font(ft, fontname = TFONT, part = "all"); ft <- fontsize(ft, size = size, part = "all")
  ft <- border_remove(ft)
  b <- fp_border(color = "black", width = 0.75)
  ft <- hline_top(ft, border = b, part = "header"); ft <- hline_bottom(ft, border = b, part = "header")
  ft <- hline_bottom(ft, border = b, part = "body")
  ft <- padding(ft, padding.top = 0.5, padding.bottom = 0.5, padding.left = 2, padding.right = 2, part = "all")
  ft <- line_spacing(ft, space = 1, part = "all")
  ft <- valign(ft, valign = "center", part = "all")
  set_table_properties(ft, layout = "fixed")
}

table_baseline <- function(dir) {
  b <- rdr(dir, "baseline.csv"); fl <- rdr(dir, "flow.csv")
  spec <- list(
    c("age", "Age, years", 0), c("male", "Male sex", NA), c("wbc1", "Day-1 WBC, \u00d710\u2079/L", 1),
    c("wbc2", "Day-2 WBC, \u00d710\u2079/L", 1), c("interval", "Hours between WBC samples", 1),
    c("hb1", "Hemoglobin, g/dL", 1), c("plt1", "Platelets, \u00d710\u2079/L", 0), c("cr1", "Creatinine, mg/dL", 2),
    c("bun1", "Blood urea nitrogen, mg/dL", 0), c("hr", "Heart rate, beats/min", 0), c("rr", "Respiratory rate, breaths/min", 0),
    c("sat", "SpO\u2082, %", 0), c("map1", "Mean arterial pressure, mmHg", 0),
    c("temp", "Highest temperature, \u00b0C", 1), c("sf", "SpO\u2082/FiO\u2082 ratio\u2021", 0), c("lac1", "Highest lactate, mmol/L", 1),
    c("gcs1", "Lowest Glasgow Coma Scale score", 0), c("abx1", "Antibiotic order, day 1", NA),
    c("icu_surg", "Surgical or postoperative ICU admission", NA),
    c("imv1", "Invasive ventilation on day 1", NA), c("vaso1", "Vasopressor on day 1", NA),
    c("steroid", "Systemic corticosteroid order before day-2 WBC*", NA), c("heme", "Hematologic malignancy", NA),
    c("copd", "Chronic obstructive pulmonary disease", NA), c("chf", "Heart failure", NA), c("dm", "Diabetes mellitus", NA),
    c("ckd", "Chronic kidney disease", NA), c("narrow", "Pneumonia as principal or admission diagnosis\u2020", NA))
  cell <- function(r, g) {
    if (r$binary) {
      n <- r[[paste0("n", g)]]; s <- r[[paste0("sum", g)]]
      sprintf("%s (%s)", fn(s), f1(100 * s / n))
    } else {
      d <- as.numeric(spec_d[[r$variable]])
      sprintf("%s (%s\u2013%s)", f1(r[[paste0("med", g)]], d), f1(r[[paste0("q1_", g)]], d), f1(r[[paste0("q3_", g)]], d))
    }
  }
  spec_d <- setNames(lapply(spec, `[`, 3), sapply(spec, `[`, 1))
  rows <- do.call(rbind, lapply(spec, function(s) {
    out <- data.frame(var = s[2])
    for (db in c("mimic", "eicu")) {
      r <- b[b$source == db & b$variable == s[1], ]
      out[[paste0(db, "_0")]] <- cell(r, 0); out[[paste0(db, "_1")]] <- cell(r, 1); out[[paste0(db, "_p")]] <- pv(r$p)
    }
    out
  }))
  hdr <- function(db, g) { f <- fl[fl$source == db, ]; sprintf("%s\n(n = %s)", c("Resolved", "Persistent")[g + 1], fn(if (g == 0) f$resolved else f$persistent)) }
  ft <- flextable(rows)
  ft <- set_header_labels(ft, var = "Characteristic", mimic_0 = hdr("mimic", 0), mimic_1 = hdr("mimic", 1), mimic_p = "P",
                          eicu_0 = hdr("eicu", 0), eicu_1 = hdr("eicu", 1), eicu_p = "P")
  ft <- add_header_row(ft, values = c("", "MIMIC-IV", "eICU-CRD"), colwidths = c(1, 3, 3))
  ft <- align(ft, j = 2:7, align = "center", part = "all")
  ft <- style_ft(ft, 7.5)
  ft <- hline(ft, i = 1, j = 2:7, border = fp_border(width = 0.5), part = "header")
  ft <- width(ft, j = 1, 2.6); ft <- width(ft, j = c(2, 3, 5, 6), 1.3); width(ft, j = c(4, 7), 0.55)
}

table_outcomes <- function(dir) {
  e <- rdr(dir, "estimates.csv")
  out <- list()
  for (db in c("mimic", "eicu")) {
    out[[length(out) + 1]] <- data.frame(o = DBL[[db]], r0 = "", r1 = "", or = "", rr = "", rd = "", p = "")
    for (k in list(c("primary", "y", "In-hospital death (primary)"), c("secondary", "icudied", "Death in the index ICU"),
                   c("secondary", "early", "In-hospital death within 7 days"))) {
      r <- e[e$source == db & e$analysis == k[1] & e$outcome == k[2], ]
      p <- if (k[1] == "primary") pv(r$OR_p) else sprintf("%s (%s)", pv(r$OR_p), pv(r$holm))
      out[[length(out) + 1]] <- data.frame(o = k[3],
        r0 = sprintf("%s/%s (%s)", fn(r$e0), fn(r$n0), f1(100 * r$e0 / r$n0)),
        r1 = sprintf("%s/%s (%s)", fn(r$e1), fn(r$n1), f1(100 * r$e1 / r$n1)),
        or = ci(r$OR, r$OR_lo, r$OR_hi), rr = ci(r$RR, r$RR_lo, r$RR_hi), rd = ci(r$RD, r$RD_lo, r$RD_hi, 1), p = p)
    }
  }
  d <- do.call(rbind, out)
  ft <- flextable(d)
  ft <- set_header_labels(ft, o = "Outcome", r0 = "Resolved\nevents/N (%)", r1 = "Persistent\nevents/N (%)",
    or = "Adjusted OR\n(95% CI)", rr = "Adjusted RR\n(95% CI)", rd = "Standardized RD,\npercentage points (95% CI)",
    p = "P (Holm P)")
  hdr_rows <- which(d$o %in% DBL)
  ft <- bold(ft, i = hdr_rows, part = "body"); ft <- italic(ft, i = hdr_rows, part = "body")
  ft <- align(ft, j = 2:7, align = "center", part = "all")
  ft <- style_ft(ft)
  width(ft, j = 1, 1.7) |> width(j = 2:3, 1.0) |> width(j = 4:5, 1.0) |> width(j = 6, 1.15) |> width(j = 7, 0.75)
}

table_gradient <- function(dir) {
  dc <- rdr(dir, "dose_categories.csv"); tj <- rdr(dir, "trajectory.csv")
  lab_d <- c("4-12" = "4\u201312 (reference)", ">12-16" = ">12\u201316", ">16-20" = ">16\u201320", ">20" = ">20")
  lab_t <- c(resolved = "Resolved, \u226412 (reference)", persistent_falling = "Persistent, falling",
             persistent_not_falling = "Persistent, not falling")
  block <- function(d, labs, title) {
    rows <- list(data.frame(c = title, m_n = "", m_r = "", m_or = "", e_n = "", e_r = "", e_or = ""))
    for (l in names(labs)) {
      m <- d[d$source == "mimic" & d$level == l, ]; ee <- d[d$source == "eicu" & d$level == l, ]
      f <- function(z) c(sprintf("%s (%s)", fn(z$n), fn(z$events)), ci(100 * z$risk, 100 * z$risk_lo, 100 * z$risk_hi, 1),
                         if (is.na(z$OR_lo)) "1" else ci(z$OR, z$OR_lo, z$OR_hi))
      a <- f(m); b <- f(ee)
      rows[[length(rows) + 1]] <- data.frame(c = labs[[l]], m_n = a[1], m_r = a[2], m_or = a[3], e_n = b[1], e_r = b[2], e_or = b[3])
    }
    rows[[length(rows) + 1]] <- data.frame(c = "P for overall difference", m_n = "", m_r = "", m_or = pv(d$p_overall[d$source == "mimic"][1]),
      e_n = "", e_r = "", e_or = pv(d$p_overall[d$source == "eicu"][1]))
    do.call(rbind, rows)
  }
  d <- rbind(block(dc, lab_d, "Day-2 WBC, \u00d710\u2079/L*"), block(tj, lab_t, "Day-1 to day-2 pattern\u2020"))
  ft <- flextable(d)
  ft <- set_header_labels(ft, c = "Exposure level", m_n = "N (deaths)", m_r = "Standardized\nmortality, % (95% CI)",
    m_or = "Adjusted OR\n(95% CI)", e_n = "N (deaths)", e_r = "Standardized\nmortality, % (95% CI)", e_or = "Adjusted OR\n(95% CI)")
  ft <- add_header_row(ft, values = c("", "MIMIC-IV", "eICU-CRD"), colwidths = c(1, 3, 3))
  hdr_rows <- which(d$m_n == "" & d$c != "P for overall difference")
  ft <- bold(ft, i = hdr_rows, part = "body")
  ft <- align(ft, j = 2:7, align = "center", part = "all")
  ft <- style_ft(ft)
  ft <- hline(ft, i = 1, j = 2:7, border = fp_border(width = 0.5), part = "header")
  width(ft, j = 1, 1.75) |> width(j = c(2, 5), 0.8) |> width(j = c(3, 6), 1.1) |> width(j = c(4, 7), 0.95)
}

ANALYSIS_LABELS <- c(primary = "Primary model", crude = "Unadjusted", demographic = "Age, sex and day-1 WBC",
  organ_support = "Primary + IMV and vasopressor on day 1", chronic = "Primary + chronic conditions",
  extended_reference = "Primary model, patients complete for the extended set", extended = "Primary + corticosteroid order, hematologic malignancy, MAP and platelets",
  full = "Primary + all additional covariates", secondary = "Secondary outcome",
  admission_pneumonia = "Pneumonia as principal (MIMIC-IV) or admission (eICU-CRD) diagnosis",
  normal_reference = "Day-2 WBC <4 \u00d710\u2079/L excluded", medication_sample = "Medication records observed, day-2 WBC \u22654",
  steroid_adjusted = "As above, adjusted for corticosteroid order", steroid_free = "No corticosteroid order before day-2 WBC",
  heme_excluded = "Hematologic malignancy excluded", sampling_interval = "WBC samples 18\u201330 h apart",
  discordance_excluded = "Discordant ICU and hospital status excluded", discordance_as_death = "Discordant status counted as death",
  site_reference = "Hospitals with both groups and both outcomes", site_intercepts = "As above, with hospital fixed intercepts",
  multiple_imputation = "Multiple imputation of missing covariates (m = 20)",
  severity_reference = "Primary model, patients complete for the severity set",
  severity_cc = "Primary + temperature, SpO\u2082/FiO\u2082, lactate, GCS, antibiotics and ICU type (complete cases)",
  severity_mi = "As above, with multiple imputation (m = 20)",
  cap_like = "Pneumonia-led admission (MIMIC-IV: principal pneumonia, or sepsis/respiratory failure first with pneumonia second or third, plus antibiotics; eICU-CRD: hospital-acquired entries excluded)",
  medical_icu = "Surgical and postoperative ICU admissions excluded",
  day1_window_ext = "Day-1 WBC window starting 6 h before ICU admission",
  meds_hospitals = "eICU-CRD hospitals with medication records", no_meds_hospitals = "eICU-CRD hospitals without medication records")

table_all_models <- function(dir) {
  e <- rdr(dir, "estimates.csv"); mi <- rdr(dir, "multiple_imputation.csv")
  keys <- c("primary", "crude", "demographic", "organ_support", "chronic", "extended_reference", "extended", "full",
            "severity_reference", "severity_cc", "severity_mi",
            "multiple_imputation", "cap_like", "medical_icu", "day1_window_ext", "meds_hospitals", "no_meds_hospitals", "normal_reference", "medication_sample", "steroid_adjusted", "steroid_free", "heme_excluded",
            "sampling_interval", "admission_pneumonia", "site_reference", "site_intercepts", "discordance_excluded", "discordance_as_death")
  rows <- lapply(keys, function(k) {
    z <- data.frame(a = ANALYSIS_LABELS[[k]])
    for (db in c("mimic", "eicu")) {
      r <- if (k %in% mi$analysis) mi[mi$source == db & mi$analysis == k, ] else e[e$source == db & e$analysis == k & e$outcome == "y", ]
      if (nrow(r) == 0) { z[[paste0(db, "_n")]] <- "Not applicable"; z[[paste0(db, "_or")]] <- ""; z[[paste0(db, "_rd")]] <- "" }
      else { z[[paste0(db, "_n")]] <- sprintf("%s/%s", fn(r$events), fn(r$n)); z[[paste0(db, "_or")]] <- ci(r$OR, r$OR_lo, r$OR_hi)
             z[[paste0(db, "_rd")]] <- ci(r$RD, r$RD_lo, r$RD_hi, 1) }
    }
    z
  })
  d <- do.call(rbind, rows)
  ft <- flextable(d)
  ft <- set_header_labels(ft, a = "Analysis", mimic_n = "Deaths/N", mimic_or = "aOR (95% CI)", mimic_rd = "RD, pp (95% CI)",
                          eicu_n = "Deaths/N", eicu_or = "aOR (95% CI)", eicu_rd = "RD, pp (95% CI)")
  ft <- add_header_row(ft, values = c("", "MIMIC-IV", "eICU-CRD"), colwidths = c(1, 3, 3))
  ft <- align(ft, j = 2:7, align = "center", part = "all"); ft <- style_ft(ft, 7)
  ft <- hline(ft, i = 1, j = 2:7, border = fp_border(width = 0.5), part = "header")
  width(ft, j = 1, 3.0) |> width(j = c(2, 5), 0.8) |> width(j = c(3, 6), 1.05) |> width(j = c(4, 7), 1.05)
}

table_missing <- function(dir) {
  m <- rdr(dir, "missingness.csv")
  labs <- c(decade = "Age", male = "Sex", logw = "Day-1 WBC", hb1 = "Hemoglobin", logcr = "Creatinine", logbun = "Blood urea nitrogen",
            hr10 = "Heart rate", rr5 = "Respiratory rate", sat = "SpO\u2082", x = "Day-2 WBC (exposure)",
            steroid = "Corticosteroid order (no medication record)", heme = "Hematologic malignancy", map1 = "Mean arterial pressure", plt1 = "Platelets",
            temp = "Temperature", lac1 = "Lactate", gcs1 = "Glasgow Coma Scale", abx1 = "Antibiotic order (no medication record)",
            fio2max1 = "FiO\u2082 not charted (21% assumed)")
  rows <- lapply(names(labs), function(k) {
    a <- m[m$source == "mimic" & m$variable == k, ]; b <- m[m$source == "eicu" & m$variable == k, ]
    data.frame(v = labs[[k]], m = sprintf("%s (%s)", fn(a$missing), f1(100 * a$missing / a$denominator)),
               e = sprintf("%s (%s)", fn(b$missing), f1(100 * b$missing / b$denominator)))
  })
  for (g in c("remeasured", "not_remeasured")) {
    a <- m[m$source == "mimic" & m$variable == g, ]; b <- m[m$source == "eicu" & m$variable == g, ]
    lab <- if (g == "remeasured") "With a day-2 WBC" else "Without a day-2 WBC"
    s <- function(z) sprintf("n = %s; deaths %s (%s%%); age %s; day-1 WBC %s", fn(z$denominator), fn(z$deaths),
                             f1(100 * z$deaths / z$denominator), f1(z$age_median, 0), f1(z$wbc1_median))
    rows[[length(rows) + 1]] <- data.frame(v = lab, m = s(a), e = s(b))
  }
  d <- do.call(rbind, rows)
  ft <- flextable(d)
  ft <- set_header_labels(ft, v = "Variable", m = "MIMIC-IV, n missing (%)", e = "eICU-CRD, n missing (%)")
  ft <- style_ft(ft, 8)
  width(ft, j = 1, 2.2) |> width(j = 2:3, 2.4)
}

table_subgroups <- function(dir) {
  s <- rdr(dir, "subgroups.csv")
  s$level <- gsub(">=", "\u2265", gsub("12-20", "12\u201320", s$level))
  labs <- c(old = "Age", male = "Sex", w1high = "Day-1 WBC", imv1 = "Invasive ventilation on day 1", vaso1 = "Vasopressor on day 1",
            steroid_m = "Corticosteroid order before day-2 WBC")
  rows <- list()
  for (k in names(labs)) {
    a <- s[s$source == "mimic" & s$modifier == k, ]; b <- s[s$source == "eicu" & s$modifier == k, ]
    rows[[length(rows) + 1]] <- data.frame(g = labs[[k]], mn = "", mor = "", mp = pv(a$p_int[1]), en = "", eor = "", ep = pv(b$p_int[1]))
    for (i in 1:2) rows[[length(rows) + 1]] <- data.frame(g = paste0("   ", a$level[i]),
      mn = sprintf("%s/%s", fn(a$events[i]), fn(a$n[i])), mor = ci(a$OR[i], a$OR_lo[i], a$OR_hi[i]), mp = "",
      en = sprintf("%s/%s", fn(b$events[i]), fn(b$n[i])), eor = ci(b$OR[i], b$OR_lo[i], b$OR_hi[i]), ep = "")
  }
  d <- do.call(rbind, rows)
  ft <- flextable(d)
  ft <- set_header_labels(ft, g = "Subgroup", mn = "Deaths/N", mor = "aOR (95% CI)", mp = "P for interaction",
                          en = "Deaths/N", eor = "aOR (95% CI)", ep = "P for interaction")
  ft <- add_header_row(ft, values = c("", "MIMIC-IV", "eICU-CRD"), colwidths = c(1, 3, 3))
  ft <- bold(ft, i = which(d$mn == ""), j = 1, part = "body")
  ft <- align(ft, j = 2:7, align = "center", part = "all"); ft <- style_ft(ft, 8)
  ft <- hline(ft, i = 1, j = 2:7, border = fp_border(width = 0.5), part = "header")
  width(ft, j = 1, 2.0) |> width(j = c(2, 5), 0.75) |> width(j = c(3, 6), 0.95) |> width(j = c(4, 7), 0.7)
}

table_time <- function(dir) {
  cs <- rdr(dir, "cif_summary.csv"); cx <- rdr(dir, "cause_specific_cox.csv"); co <- rdr(dir, "continuous.csv")
  ev <- rdr(dir, "evalue.csv"); tj <- rdr(dir, "trajectory.csv"); sp <- rdr(dir, "spline_curves.csv")
  row <- function(lab, f) data.frame(m = lab, a = f("mimic"), b = f("eicu"))
  d <- rbind(
    row("Cumulative incidence of in-hospital death at day 30 after the landmark, resolved, % (95% CI)", function(s) {
      z <- cs[cs$source == s, ]; ci(100 * z$cif30_0, 100 * (z$cif30_0 - 1.959964 * z$se30_0), 100 * (z$cif30_0 + 1.959964 * z$se30_0), 1) }),
    row("Cumulative incidence at day 30, persistent, % (95% CI)", function(s) {
      z <- cs[cs$source == s, ]; ci(100 * z$cif30_1, 100 * (z$cif30_1 - 1.959964 * z$se30_1), 100 * (z$cif30_1 + 1.959964 * z$se30_1), 1) }),
    row("Gray's test, P", function(s) pv(cs$gray_p[cs$source == s])),
    row("Cause-specific hazard ratio for in-hospital death, adjusted (95% CI)", function(s) {
      z <- cx[cx$source == s, ]; ci(z$HR, z$HR_lo, z$HR_hi) }),
    row("Day-2 WBC as a continuous variable, aOR per 5 \u00d710\u2079/L (95% CI)", function(s) {
      z <- co[co$source == s, ]; ci(z$OR, z$OR_lo, z$OR_hi) }),
    row("Persistent not falling vs persistent falling, aOR (95% CI)", function(s) {
      z <- tj[tj$source == s, ][1, ]; ci(z$OR_nf_vs_f, z$OR_nf_vs_f_lo, z$OR_nf_vs_f_hi) }),
    row("E-value for the standardized risk ratio (confidence limit)", function(s) {
      z <- ev[ev$source == s, ]; sprintf("%s (%s)", f2(z$evalue), f2(z$evalue_lo)) }),
    row("Day-2 WBC, restricted cubic spline: P for nonlinearity", function(s) pv(sp$p_nonlinear[sp$source == s & sp$var == "wbc2"][1])),
    row("WBC2/WBC1 ratio, restricted cubic spline: P for overall association; P for nonlinearity", function(s) {
      z <- sp[sp$source == s & sp$var == "ratio", ][1, ]; sprintf("%s; %s", pv(z$p_overall), pv(z$p_nonlinear)) }))
  ft <- flextable(d)
  ft <- set_header_labels(ft, m = "Measure", a = "MIMIC-IV", b = "eICU-CRD")
  ft <- align(ft, j = 2:3, align = "center", part = "all"); ft <- style_ft(ft, 8)
  width(ft, j = 1, 3.6) |> width(j = 2:3, 1.4)
}

table_thresholds <- function(dir) {
  th <- rdr(dir, "trajectory_thresholds.csv")
  labs <- c(resolved = "Resolved, \u226412 (reference)", persistent_falling = "Persistent, falling", persistent_not_falling = "Persistent, not falling")
  rows <- list()
  for (pc in c(10, 20)) {
    rows[[length(rows) + 1]] <- data.frame(c = sprintf("Falling defined as a decrease of at least %d%%", pc), m_n = "", m_r = "", m_or = "", e_n = "", e_r = "", e_or = "")
    for (l in names(labs)) {
      f <- function(z) c(sprintf("%s (%s)", fn(z$n), fn(z$events)), ci(100 * z$risk, 100 * z$risk_lo, 100 * z$risk_hi, 1),
                         if (is.na(z$OR_lo)) "1" else ci(z$OR, z$OR_lo, z$OR_hi))
      a <- f(th[th$source == "mimic" & th$threshold == pc & th$level == l, ]); b <- f(th[th$source == "eicu" & th$threshold == pc & th$level == l, ])
      rows[[length(rows) + 1]] <- data.frame(c = labs[[l]], m_n = a[1], m_r = a[2], m_or = a[3], e_n = b[1], e_r = b[2], e_or = b[3])
    }
  }
  d <- do.call(rbind, rows); ft <- flextable(d)
  ft <- set_header_labels(ft, c = "Pattern", m_n = "N (deaths)", m_r = "Standardized mortality, % (95% CI)", m_or = "aOR (95% CI)",
                          e_n = "N (deaths)", e_r = "Standardized mortality, % (95% CI)", e_or = "aOR (95% CI)")
  ft <- add_header_row(ft, values = c("", "MIMIC-IV", "eICU-CRD"), colwidths = c(1, 3, 3))
  ft <- bold(ft, i = which(d$m_n == ""), part = "body"); ft <- align(ft, j = 2:7, align = "center", part = "all"); ft <- style_ft(ft, 8)
  ft <- hline(ft, i = 1, j = 2:7, border = fp_border(width = 0.5), part = "header")
  width(ft, j = 1, 2.4) |> width(j = c(2, 5), 0.8) |> width(j = c(3, 6), 1.2) |> width(j = c(4, 7), 1.0)
}

table_medhosp <- function(dir) {
  m <- rdr(dir, "eicu_medication_hospitals.csv"); e <- rdr(dir, "estimates.csv")
  rows <- lapply(c("with", "without"), function(g) {
    z <- m[m$group == g, ]; r <- e[e$source == "eicu" & e$analysis == if (g == "with") "meds_hospitals" else "no_meds_hospitals", ]
    data.frame(g = if (g == "with") "Hospitals with medication records" else "Hospitals without medication records",
               h = fn(z$hospitals), n = fn(z$n), d = sprintf("%s (%s)", fn(z$deaths), f1(100 * z$deaths / z$n)), age = f1(z$age, 0),
               w = f1(z$wbc1), p = f1(100 * z$persistent), or = ci(r$OR, r$OR_lo, r$OR_hi))
  })
  d <- do.call(rbind, rows); ft <- flextable(d)
  ft <- set_header_labels(ft, g = "eICU-CRD hospitals", h = "Hospitals", n = "Patients", d = "Deaths (%)", age = "Median age, years",
                          w = "Median day-1 WBC", p = "Persistent leukocytosis, %", or = "aOR (95% CI)")
  ft <- align(ft, j = 2:8, align = "center", part = "all"); ft <- style_ft(ft, 8)
  width(ft, j = 1, 2.2) |> width(j = 2:7, 0.85) |> width(j = 8, 1.2)
}

write_tables <- function(dir, file) {
  doc <- read_docx()
  for (t in list(table_baseline, table_outcomes, table_gradient, table_all_models, table_missing, table_subgroups, table_time,
                 table_thresholds, table_medhosp)) {
    doc <- body_add_flextable(doc, t(dir)); doc <- body_add_break(doc)
  }
  print(doc, target = file)
}

if (sys.nframe() == 0) {
  a <- commandArgs(trailingOnly = TRUE)
  write_tables(a[1], file.path(a[1], "tables.docx"))
  cat("Tables written\n")
}
