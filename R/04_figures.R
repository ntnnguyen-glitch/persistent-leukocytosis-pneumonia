# Figures from the aggregate results. Usage: Rscript R/04_figures.R <results dir>
suppressPackageStartupMessages({library(ggplot2); library(grid); library(patchwork); library(ragg)})
args <- commandArgs(trailingOnly = TRUE); res_dir <- args[1]
fig_dir <- file.path(res_dir, "figures"); dir.create(fig_dir, showWarnings = FALSE)
rd <- function(f) read.csv(file.path(res_dir, f), stringsAsFactors = FALSE)
FONT <- "Arial"
COL <- c(resolved = "#0072B2", persistent = "#D55E00")
DBN <- c(mimic = "MIMIC-IV", eicu = "eICU-CRD")
fmt <- function(x) formatC(x, format = "d", big.mark = ",")
save_fig <- function(p, name, w, h, dpi = 600, draw = NULL) {
  for (dev in c("tiff", "png")) {
    f <- file.path(fig_dir, paste0(name, ".", dev))
    if (dev == "tiff") agg_tiff(f, width = w, height = h, units = "mm", res = dpi, compression = "lzw", background = "white")
    else agg_png(f, width = w, height = h, units = "mm", res = 300, background = "white")
    if (is.null(draw)) print(p) else draw()
    invisible(dev.off())
  }
}
theme_pub <- theme_classic(base_size = 8, base_family = FONT) +
  theme(axis.text = element_text(colour = "black", size = 7), axis.line = element_line(linewidth = 0.35),
        axis.ticks = element_line(linewidth = 0.35), legend.position = "bottom", legend.title = element_blank(),
        legend.text = element_text(size = 7), plot.tag = element_text(face = "bold", size = 9),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 8))

## Figure 1: cohort flow -------------------------------------------------------------
flow <- rd("flow.csv")
draw_flow <- function() {
  grid.newpage()
  W <- 174; H <- 150
  pushViewport(viewport(width = unit(W, "mm"), height = unit(H, "mm")))
  gp_txt <- gpar(fontfamily = FONT, fontsize = 7, lineheight = 1.05)
  box <- function(x, y, w, h, lab, bold_first = FALSE) {
    grid.rect(unit(x, "mm"), unit(y, "mm"), unit(w, "mm"), unit(h, "mm"), gp = gpar(lwd = 0.6, fill = "white"))
    grid.text(lab, unit(x - w / 2 + 2, "mm"), unit(y, "mm"), just = "left", gp = gp_txt)
  }
  gap <- 1.2
  arrow_v <- function(x, y_from, y_to) grid.lines(unit(c(x, x), "mm"), unit(c(y_from, y_to + gap), "mm"),
    arrow = arrow(length = unit(1.6, "mm"), type = "closed"), gp = gpar(lwd = 0.6, fill = "black"))
  arrow_h <- function(x_from, x_to, y) grid.lines(unit(c(x_from, x_to - gap), "mm"), unit(c(y, y), "mm"),
    arrow = arrow(length = unit(1.6, "mm"), type = "closed"), gp = gpar(lwd = 0.6, fill = "black"))
  panel <- function(f, x0, tag) {
    grid.text(paste0(tag, "  ", DBN[[f$source]]), unit(x0 + 1, "mm"), unit(H - 10, "mm"), just = "left",
              gp = gpar(fontfamily = FONT, fontsize = 9, fontface = "bold"))
    cx <- x0 + 24; bw <- 44; ex <- x0 + 63; ew <- 36
    ys <- c(129, 102, 75, 48); bh <- 13
    box(cx, ys[1], bw, bh, sprintf("Adults with coded pneumonia,\nfirst ICU stay of the admission\n(n = %s)", fmt(f$total)))
    box(cx, ys[2], bw, bh, sprintf("In the ICU and alive in\nhospital beyond 48 h\n(n = %s)", fmt(f$at48)))
    box(cx, ys[3], bw, bh, sprintf("First day-1 WBC\n>12 \u00d7 10\u2079/L\n(n = %s)", fmt(f$high)))
    box(cx, ys[4], bw, bh, sprintf("Analyzed cohort\n(n = %s; %s deaths)", fmt(f$usable), fmt(f$deaths0 + f$deaths1)))
    eh <- 13
    box(ex, (ys[1] + ys[2]) / 2, ew, eh, sprintf("Excluded (n = %s):\nleft the ICU or died\nwithin 48 h", fmt(f$total - f$at48)))
    box(ex, (ys[2] + ys[3]) / 2, ew, eh, sprintf("Excluded (n = %s):\nno day-1 WBC, %s\nday-1 WBC \u226412, %s",
        fmt(f$at48 - f$high), fmt(f$at48 - f$wbc1), fmt(f$wbc1_low)))
    box(ex, (ys[3] + ys[4]) / 2, ew, eh, sprintf("Excluded (n = %s):\nno day-2 WBC, %s\nmissing covariate, %s",
        fmt(f$high - f$usable), fmt(f$no_wbc2), fmt(f$missing_cov)))
    for (i in 1:3) {
      arrow_v(cx, ys[i] - bh / 2, ys[i + 1] + bh / 2)
      arrow_h(cx, ex - ew / 2, (ys[i] + ys[i + 1]) / 2)
    }
    gy <- 14; gw <- 40; gxl <- x0 + 21; gxr <- x0 + 64; gh <- 15
    box(gxl, gy, gw, gh, sprintf("Resolved leukocytosis\nday-2 WBC \u226412 \u00d7 10\u2079/L\nn = %s; %s deaths",
        fmt(f$resolved), fmt(f$deaths0)))
    box(gxr, gy, gw, gh, sprintf("Persistent leukocytosis\nday-2 WBC >12 \u00d7 10\u2079/L\nn = %s; %s deaths",
        fmt(f$persistent), fmt(f$deaths1)))
    ymid <- 30
    grid.lines(unit(c(cx, cx), "mm"), unit(c(ys[4] - bh / 2, ymid), "mm"), gp = gpar(lwd = 0.6))
    grid.lines(unit(c(gxl, gxr), "mm"), unit(c(ymid, ymid), "mm"), gp = gpar(lwd = 0.6))
    for (gx in c(gxl, gxr)) arrow_v(gx, ymid, gy + gh / 2)
  }
  panel(flow[flow$source == "mimic", ], 0, "A")
  panel(flow[flow$source == "eicu", ], 88, "B")
  popViewport()
}
save_fig(NULL, "Figure1", 174, 150, dpi = 800, draw = draw_flow)

## Figure 2: cumulative incidence of in-hospital death after the landmark ---------------
cc <- rd("cif_curves.csv"); cs <- rd("cif_summary.csv")
cc$grp <- factor(ifelse(cc$x == 1, "Persistent leukocytosis", "Resolved leukocytosis"),
                 levels = c("Resolved leukocytosis", "Persistent leukocytosis"))
cif_panel <- function(s, tag) {
  d <- cc[cc$source == s, ]; m <- cs[cs$source == s, ]
  lab <- sprintf("Day 30: %.1f%% vs %.1f%%\nGray's test P %s", 100 * m$cif30_1, 100 * m$cif30_0,
                 ifelse(m$gray_p < 0.001, "<0.001", sprintf("= %.3f", m$gray_p)))
  ggplot(d, aes(day, 100 * cif, colour = grp, fill = grp)) +
    geom_ribbon(aes(ymin = 100 * lo, ymax = 100 * hi), alpha = 0.15, colour = NA) +
    geom_step(linewidth = 0.6) +
    annotate("text", x = 0.5, y = 33, label = lab, hjust = 0, vjust = 1, size = 2.5, family = FONT) +
    scale_colour_manual(values = unname(COL)) + scale_fill_manual(values = unname(COL)) +
    scale_x_continuous("Days after the 48-h landmark", breaks = seq(0, 30, 5), expand = c(0.01, 0)) +
    scale_y_continuous("Cumulative incidence of in-hospital death (%)", limits = c(0, 34), breaks = seq(0, 30, 5),
                       expand = c(0, 0)) +
    labs(tag = tag, title = DBN[[s]]) + theme_pub + theme(plot.title = element_text(size = 8, face = "bold", hjust = 0.5))
}
p2 <- (cif_panel("mimic", "A") | cif_panel("eicu", "B")) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_fig(p2, "Figure2", 174, 85)

## Figure 3: exposure gradient --------------------------------------------------------
dc <- rd("dose_categories.csv"); tj <- rd("trajectory.csv")
dc$level <- factor(dc$level, levels = c("4-12", ">12-16", ">16-20", ">20"),
                   labels = c("4\u201312", ">12\u201316", ">16\u201320", ">20"))
tj$level <- factor(tj$level, levels = c("resolved", "persistent_falling", "persistent_not_falling"),
                   labels = c("Resolved\n(\u226412)", "Persistent,\nfalling", "Persistent,\nnot falling"))
grad <- function(d, xlab, tag) {
  d$db <- factor(DBN[d$source], levels = DBN)
  ggplot(d, aes(level, 100 * risk, colour = db, shape = db)) +
    geom_errorbar(aes(ymin = 100 * risk_lo, ymax = 100 * risk_hi), width = 0.15, linewidth = 0.4,
                  position = position_dodge(0.45)) +
    geom_point(size = 1.8, position = position_dodge(0.45)) +
    geom_text(aes(y = 100 * risk_hi + 1.2, label = sprintf("%.1f", 100 * risk)), size = 2.2, family = FONT,
              position = position_dodge(0.45), show.legend = FALSE) +
    scale_colour_manual(values = c("#0072B2", "#D55E00")) + scale_shape_manual(values = c(16, 17)) +
    scale_y_continuous("Standardized in-hospital mortality (%)", limits = c(0, 40), breaks = seq(0, 40, 10), expand = c(0, 0)) +
    labs(x = xlab, tag = tag) + theme_pub
}
p3 <- (grad(dc, "Day-2 WBC (\u00d7 10\u2079/L)", "A") | grad(tj, "Day-1 to day-2 WBC pattern", "B")) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_fig(p3, "Figure3", 174, 85)

## Figure 4: forest plot of all association analyses ----------------------------------
es <- rd("estimates.csv"); mi <- rd("multiple_imputation.csv")
rows <- list(
  c("Primary outcome", NA, NA),
  c("In-hospital death (primary model)", "primary", "y"),
  c("Secondary outcomes", NA, NA),
  c("Death in the index ICU", "secondary", "icudied"),
  c("In-hospital death within 7 days", "secondary", "early"),
  c("Confounding control", NA, NA),
  c("Unadjusted", "crude", "y"),
  c("Age, sex and day-1 WBC", "demographic", "y"),
  c("+ IMV and vasopressor on day 1", "organ_support", "y"),
  c("+ chronic conditions", "chronic", "y"),
  c("+ corticosteroid, hematologic cancer, MAP, platelets", "extended", "y"),
  c("All of the above", "full", "y"),
  c("+ severity set, complete cases", "severity_cc", "y"),
  c("+ severity set, multiple imputation", "severity_mi", "y"),
  c("Hospital fixed intercepts", "site_intercepts", "y"),
  c("Sensitivity analyses", NA, NA),
  c("Multiple imputation of covariates", "multiple_imputation", "y"),
  c("Pneumonia-led admission definition", "cap_like", "y"),
  c("Surgical/postoperative ICU excluded", "medical_icu", "y"),
  c("Day-1 window from 6 h before ICU", "day1_window_ext", "y"),
  c("eICU hospitals with medication records", "meds_hospitals", "y"),
  c("Day-2 WBC <4 excluded", "normal_reference", "y"),
  c("No corticosteroid order before day-2 WBC", "steroid_free", "y"),
  c("Hematologic cancer excluded", "heme_excluded", "y"),
  c("Samples 18\u201330 h apart", "sampling_interval", "y"),
  c("Pneumonia as principal or admission diagnosis", "admission_pneumonia", "y"),
  c("Discordant ICU/hospital status excluded", "discordance_excluded", "y"))
es2 <- rbind(es[, c("source", "analysis", "outcome", "n", "events", "OR", "OR_lo", "OR_hi")],
             data.frame(source = mi$source, analysis = mi$analysis, outcome = "y", n = mi$n, events = mi$events,
                        OR = mi$OR, OR_lo = mi$OR_lo, OR_hi = mi$OR_hi))
fd <- do.call(rbind, lapply(seq_along(rows), function(i) {
  r <- rows[[i]]
  do.call(rbind, lapply(names(DBN), function(s) {
    hit <- if (is.na(r[2])) NULL else es2[es2$source == s & es2$analysis == r[2] & es2$outcome == r[3], ]
    data.frame(row = i, label = r[1], header = is.na(r[2]), source = s,
               OR = if (length(hit) && nrow(hit)) hit$OR else NA, lo = if (length(hit) && nrow(hit)) hit$OR_lo else NA,
               hi = if (length(hit) && nrow(hit)) hit$OR_hi else NA)
  }))
}))
nr <- length(rows)
fd$ypos <- nr - fd$row + 1 + ifelse(fd$source == "mimic", 0.15, -0.15)
fd$db <- factor(DBN[fd$source], levels = DBN)
labs_df <- unique(fd[, c("row", "label", "header")]); labs_df$y <- nr - labs_df$row + 1
txt <- function(s) {
  z <- fd[fd$source == s & !fd$header, ]
  z$txt <- ifelse(is.na(z$OR), "Not applicable", sprintf("%.2f (%.2f\u2013%.2f)", z$OR, z$lo, z$hi))
  z$y <- nr - z$row + 1; z
}
xmin <- 0.5; xmax <- 8
stopifnot(min(fd$lo, na.rm = TRUE) > xmin, max(fd$hi, na.rm = TRUE) < xmax)
pl <- ggplot(labs_df) + geom_text(aes(0, y, label = label, fontface = ifelse(header, "bold", "plain")),
  hjust = 0, size = 2.4, family = FONT) + xlim(0, 1) + scale_y_continuous(limits = c(0.4, nr + 1.3), expand = c(0, 0)) +
  annotate("text", x = 0, y = nr + 1, label = "Analysis", hjust = 0, fontface = "bold", size = 2.5, family = FONT) +
  theme_void()
pm <- ggplot(fd[!fd$header, ], aes(OR, ypos, colour = db, shape = db)) +
  geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, colour = "grey40") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.4, na.rm = TRUE, orientation = "y") +
  geom_point(size = 1.4, na.rm = TRUE) +
  scale_x_log10("Adjusted odds ratio (95% CI)", limits = c(xmin, xmax), breaks = c(0.5, 1, 2, 4, 8), labels = c("0.5", "1", "2", "4", "8")) +
  scale_y_continuous(limits = c(0.4, nr + 1.3), expand = c(0, 0)) +
  scale_colour_manual(values = c("#0072B2", "#D55E00")) + scale_shape_manual(values = c(16, 17)) +
  theme_pub + theme(axis.line.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
                    axis.title.y = element_blank())
ptxt <- function(s) {
  z <- txt(s)
  ggplot(z) + geom_text(aes(0, y, label = txt), hjust = 0, size = 2.3, family = FONT) +
    annotate("text", x = 0, y = nr + 1, label = DBN[[s]], hjust = 0, fontface = "bold", size = 2.5, family = FONT) +
    xlim(0, 1) + scale_y_continuous(limits = c(0.4, nr + 1.3), expand = c(0, 0)) + theme_void()
}
p4 <- pl + pm + ptxt("mimic") + ptxt("eicu") + plot_layout(widths = c(2.25, 1.6, 0.95, 0.95), guides = "collect") &
  theme(legend.position = "bottom", plot.margin = margin(2, 2, 2, 2))
save_fig(p4, "Figure4", 174, 165)

## Supplementary Figure S1: effect modification -------------------------------------
sg <- rd("subgroups.csv")
sg$level <- gsub(">=", "\u2265", gsub("12-20", "12\u201320", sg$level))
sg$level <- factor(sg$level, levels = rev(unique(sg$level)))
sg$db <- factor(DBN[sg$source], levels = DBN)
sg$mod <- factor(sg$modifier, levels = unique(sg$modifier),
  labels = c("Age", "Sex", "Day-1 WBC", "Invasive ventilation", "Vasopressor", "Corticosteroid order"))
sg$pint <- sprintf("P for interaction %s", ifelse(sg$p_int < 0.001, "<0.001", sprintf("%.2f", sg$p_int)))
ps <- ggplot(sg, aes(OR, level, colour = db, shape = db)) +
  geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, colour = "grey40") +
  geom_errorbar(aes(xmin = OR_lo, xmax = OR_hi), width = 0, linewidth = 0.4, position = position_dodge(0.5), orientation = "y") +
  geom_point(size = 1.4, position = position_dodge(0.5)) +
  facet_grid(mod ~ db, scales = "free_y", switch = "y") +
  geom_text(data = unique(sg[, c("mod", "db", "pint")]), aes(x = 0.26, y = Inf, label = pint), inherit.aes = FALSE,
            hjust = 0, vjust = 1.3, size = 2.2, family = FONT) +
  scale_x_log10("Adjusted odds ratio (95% CI)", limits = c(0.25, 6), breaks = c(0.25, 0.5, 1, 2, 4), labels = c("0.25", "0.5", "1", "2", "4")) +
  scale_colour_manual(values = c("#0072B2", "#D55E00"), guide = "none") + scale_shape_manual(values = c(16, 17), guide = "none") +
  theme_pub + theme(axis.title.y = element_blank(), strip.placement = "outside", strip.text.y.left = element_text(angle = 0),
                    panel.spacing = unit(2, "mm"))
stopifnot(min(sg$OR_lo) > 0.25, max(sg$OR_hi) < 6)
save_fig(ps, "FigureS1", 174, 150)
cat("Figures written to", fig_dir, "\n")

## Supplementary Figure S2: restricted cubic splines -----------------------------------
sp <- rd("spline_curves.csv")
sp$db <- factor(DBN[sp$source], levels = DBN)
spl <- function(v, xl, tag) {
  z <- sp[sp$var == v, ]
  lab <- do.call(rbind, lapply(split(z, z$db), function(q) data.frame(db = q$db[1], txt = sprintf("P nonlinearity %s",
    ifelse(q$p_nonlinear[1] < 0.001, "<0.001", sprintf("%.2f", q$p_nonlinear[1]))))))
  ggplot(z, aes(x, 100 * risk)) + geom_ribbon(aes(ymin = 100 * lo, ymax = 100 * hi), fill = "grey80") +
    geom_line(linewidth = 0.6, colour = "#0072B2") + facet_wrap(~db, nrow = 1) +
    geom_text(data = lab, aes(x = -Inf, y = Inf, label = txt), hjust = -0.05, vjust = 1.5, size = 2.4, family = FONT, inherit.aes = FALSE) +
    scale_y_continuous("Standardized in-hospital mortality (%)", limits = c(0, 50)) + labs(x = xl, tag = tag) + theme_pub
}
ps2 <- spl("wbc2", "Day-2 WBC (\u00d7 10\u2079/L)", "A") / spl("ratio", "Day-2 to day-1 WBC ratio", "B")
stopifnot(max(100 * sp$hi) < 50, min(100 * sp$lo) > 0)
save_fig(ps2, "FigureS2", 174, 150)
