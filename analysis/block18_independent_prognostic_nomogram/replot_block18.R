#!/usr/bin/env Rscript
# Replot Block18: independent prognostic & nomogram.
# Reads precomputed TSVs in data/. Reuses saved survival data to build a
# nomogram visual via rms (no re-fit of any analytical decision).

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(data.table)
  library(survival)
  library(rms)
  library(grid)
})

find_project_root <- function() {
  d <- tryCatch({
    args <- commandArgs(trailingOnly = FALSE)
    file_arg <- args[grep("^--file=", args)]
    if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1])))
    else getwd()
  }, error = function(e) getwd())
  for (i in 1:10) {
    if (dir.exists(file.path(d, "analysis")) && dir.exists(file.path(d, "data"))) return(d)
    parent <- dirname(d); if (parent == d) break; d <- parent
  }
  stop("Cannot find project root")
}
PROJECT_ROOT <- find_project_root()
setwd(PROJECT_ROOT)

block_dir <- file.path(PROJECT_ROOT, "results", "block18_independent_prognostic_nomogram")
data_dir  <- file.path(block_dir, "data")
fig_dir   <- file.path(block_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

uni   <- fread(file.path(data_dir, "block18_univariate_cox_ph.tsv"))
mlt   <- fread(file.path(data_dir, "block18_multivariate_cox.tsv"))
calib <- fread(file.path(data_dir, "block18_nomogram_calibration_grouped.tsv"))
troc  <- fread(file.path(data_dir, "block18_nomogram_time_roc.tsv"))
surv  <- fread(file.path(data_dir, "block18_tcga_survival_clinical_with_scaled_risk.tsv"))

fmt_p_one <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 1e-4) return(formatC(p, format = "e", digits = 1))
  formatC(p, format = "fg", digits = 3)
}
fmt_p <- function(p) vapply(p, fmt_p_one, character(1))

theme_clean <- theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 11),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank())

# ---------- A & B: forest plots ----------
plot_forest <- function(tab, title) {
  d <- copy(tab)
  d[, label_use := ifelse(is.na(label) | label == "", term, label)]
  d[, label_use := factor(label_use, levels = rev(label_use))]
  d[, sig := ifelse(p_value < 0.05, "p < 0.05", "n.s.")]
  d[, lab := sprintf("HR = %.2f (%.2f-%.2f), p = %s",
                     HR, lower95, upper95, fmt_p(p_value))]
  xmin <- min(d$lower95, na.rm = TRUE) * 0.85
  xmax <- max(d$upper95, na.rm = TRUE) * 1.05
  ggplot(d, aes(x = HR, y = label_use, color = sig)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
    geom_errorbarh(aes(xmin = lower95, xmax = upper95), height = 0.18, linewidth = 0.55) +
    geom_point(size = 2.8) +
    geom_text(aes(label = lab), hjust = -0.05, vjust = -0.9, size = 2.7, color = "black") +
    scale_x_log10(breaks = c(0.5, 1, 2, 4),
                  limits = c(min(0.5, xmin), max(5, xmax))) +
    scale_color_manual(values = c("p < 0.05" = "#d7263d", "n.s." = "#777777")) +
    labs(title = title, x = "Hazard ratio (log scale)", y = NULL, color = NULL) +
    theme_clean +
    theme(legend.position = "top",
          legend.key.size = unit(8, "pt"))
}

# ---------- C: nomogram (base R, save then read as image) ----------
build_nomogram <- function() {
  sf <- surv[!is.na(scaled_risk_score) & !is.na(stage_collapsed) &
              !is.na(surv_time) & !is.na(surv_event),
              .(surv_time, surv_event, scaled_risk_score, stage_collapsed)]
  sf[, stage_collapsed := factor(stage_collapsed, levels = c("I", "II", "III-IV"))]
  sf <- as.data.frame(sf)
  dd <<- datadist(sf); options(datadist = "dd")
  cph_fit <- cph(Surv(surv_time, surv_event) ~ scaled_risk_score + stage_collapsed,
                 data = sf, x = TRUE, y = TRUE, surv = TRUE)
  surv_obj <- Survival(cph_fit)
  nomogram(cph_fit,
           fun = list(function(lp) surv_obj(365, lp),
                      function(lp) surv_obj(1095, lp),
                      function(lp) surv_obj(1825, lp)),
           funlabel = c("1-year OS", "3-year OS", "5-year OS"),
           lp = FALSE)
}
nom <- build_nomogram()

save_nomogram <- function(path_png, path_pdf, w = 8, h = 6) {
  png(path_png, width = w, height = h, units = "in", res = 600); par(mar = c(3, 1, 2, 1))
  plot(nom, xfrac = 0.42, cex.axis = 0.75, cex.var = 0.9, lmgp = 0.18)
  title("C. Nomogram: scaled risk + AJCC stage", line = 0.5, cex.main = 1.05, font.main = 2)
  dev.off()
  pdf(path_pdf, width = w, height = h); par(mar = c(3, 1, 2, 1))
  plot(nom, xfrac = 0.42, cex.axis = 0.75, cex.var = 0.9, lmgp = 0.18)
  title("C. Nomogram: scaled risk + AJCC stage", line = 0.5, cex.main = 1.05, font.main = 2)
  dev.off()
}

# ---------- D: calibration ----------
plot_calibration <- function() {
  d <- copy(calib)
  d[, time := factor(time, levels = c("1-year", "3-year", "5-year"))]
  pal <- c("1-year" = "#1f4e79", "3-year" = "#d7263d", "5-year" = "#2a9d8f")
  ggplot(d, aes(x = predicted, y = observed, color = time, fill = time)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.15, color = NA) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 2.4, shape = 21, color = "black") +
    scale_color_manual(values = pal) + scale_fill_manual(values = pal) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(title = "D. Nomogram calibration",
         x = "Predicted OS probability", y = "Observed OS (KM)",
         color = NULL, fill = NULL) +
    theme_clean +
    theme(legend.position = c(0.85, 0.18),
          legend.background = element_rect(fill = alpha("white", 0.6), color = NA),
          legend.key.size = unit(8, "pt"))
}

# ---------- E: time-dependent ROC ----------
plot_timeroc <- function() {
  d <- copy(troc)
  d[, time := factor(time, levels = c("1-year", "3-year", "5-year"))]
  pal <- c("1-year" = "#1f4e79", "3-year" = "#d7263d", "5-year" = "#2a9d8f")
  auc_lbl <- unique(d[, .(time, AUC)])
  auc_lbl[, lab := sprintf("%s AUC = %.3f", time, AUC)]
  ggplot(d, aes(x = FP, y = TP, color = time)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
    geom_line(linewidth = 0.85) +
    annotate("text", x = 0.55, y = c(0.20, 0.13, 0.06),
             label = auc_lbl$lab[match(c("1-year","3-year","5-year"), auc_lbl$time)],
             color = pal[c("1-year","3-year","5-year")],
             hjust = 0, size = 3.2, fontface = "bold") +
    scale_color_manual(values = pal) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(title = "E. Time-dependent ROC (nomogram)",
         x = "False positive rate", y = "True positive rate", color = NULL) +
    theme_clean + theme(legend.position = "none")
}

pA <- plot_forest(uni, "A. Univariate Cox (TCGA-LIHC)")
pB <- plot_forest(mlt, "B. Multivariate Cox (TCGA-LIHC)")
pD <- plot_calibration()
pE <- plot_timeroc()

# ---------- Save individuals ----------
save_panel <- function(plt, name, w, h) {
  ggsave(file.path(fig_dir, paste0("Block18_panel_", name, ".png")),
         plt, width = w, height = h, dpi = 600, bg = "white")
  ggsave(file.path(fig_dir, paste0("Block18_panel_", name, ".pdf")),
         plt, width = w, height = h, bg = "white")
  message("  wrote Block18_panel_", name, ".png/pdf")
}
save_panel(pA, "A_univariate_forest",   8.5, 4.0)
save_panel(pB, "B_multivariate_forest", 8.5, 3.6)
save_nomogram(file.path(fig_dir, "Block18_panel_C_nomogram.png"),
              file.path(fig_dir, "Block18_panel_C_nomogram.pdf"))
message("  wrote Block18_panel_C_nomogram.png/pdf")
save_panel(pD, "D_calibration", 5.2, 5.2)
save_panel(pE, "E_time_roc",    5.2, 5.2)

# ---------- Master figure with all five panels ----------
nomo_png <- file.path(fig_dir, "Block18_panel_C_nomogram.png")
nomo_grob <- ggdraw() + draw_image(nomo_png)

row1 <- plot_grid(pA, pB, ncol = 2, rel_widths = c(1, 1))
row2 <- plot_grid(nomo_grob, ncol = 1)
row3 <- plot_grid(pD, pE, ncol = 2, rel_widths = c(1, 1))

master <- plot_grid(row1, row2, row3, ncol = 1, rel_heights = c(1, 1.1, 1.05))
master <- ggdraw() +
  draw_label("Block 18 - Independent prognostic value & nomogram",
             fontface = "bold", size = 14, x = 0.5, y = 0.99) +
  draw_plot(master, y = 0, height = 0.97)

ggsave(file.path(fig_dir, "Block18_master_clean.png"),
       master, width = 14, height = 15, dpi = 600, bg = "white")
ggsave(file.path(fig_dir, "Block18_master_clean.pdf"),
       master, width = 14, height = 15, bg = "white")
message("wrote Block18_master_clean.png/pdf")
message("Done.")
