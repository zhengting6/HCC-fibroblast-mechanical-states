#!/usr/bin/env Rscript
# Block24 replot: drug sensitivity
# Panels: A volcano of differential drugs, B ranked top differential lollipop,
#         C high-risk sensitive top boxplots, D low-risk sensitive top boxplots

suppressPackageStartupMessages({
  library(ggplot2); library(cowplot); library(data.table)
  library(tidyr); library(dplyr); library(ggrepel); library(patchwork)
})

find_project_root <- function() {
  d <- tryCatch({
    args <- commandArgs(trailingOnly = FALSE)
    file_arg <- args[grep("^--file=", args)]
    if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1])))
    else if (!is.null(sys.frames()[[1]]$ofile)) dirname(normalizePath(sys.frames()[[1]]$ofile))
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

BLOCK_DIR <- file.path(PROJECT_ROOT, "results", "block24_drug_sensitivity_analysis")
DATA_DIR  <- file.path(BLOCK_DIR, "data")
FIG_DIR   <- file.path(BLOCK_DIR, "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

risk_colors <- c(Low = "#2E86AB", High = "#E63946")

cmp  <- fread(file.path(DATA_DIR, "block24_drug_group_comparison.tsv"))
diff <- fread(file.path(DATA_DIR, "block24_differential_drugs_p_lt_0.05.tsv"))
pred <- fread(file.path(DATA_DIR, "block24_drug_predictions_by_sample.tsv"))

# attach risk_group via block21 estimate
est <- fread(file.path(PROJECT_ROOT, "results", "block21_immune_microenvironment",
                       "data", "block21_estimate_scores_by_sample.tsv"))
sample_risk <- est[, .(sample_id, risk_group)]
pred <- merge(pred, sample_risk, by = "sample_id")
pred[, risk_group := factor(risk_group, levels = c("Low","High"))]
clean_name <- function(x) sub("_\\d+$", "", x)

# =========================================================
# Panel A: volcano
# =========================================================
make_panelA <- function() {
  d <- copy(cmp)
  d[, neg_log10_fdr := -log10(pmax(FDR, 1e-300))]
  d[, sig_class := fcase(
    FDR < 0.05 & delta_median < 0, "High-risk sensitive",
    FDR < 0.05 & delta_median > 0, "Low-risk sensitive",
    default = "NS")]
  d[, drug_clean := clean_name(drug)]
  top_high <- d[sig_class == "High-risk sensitive"][order(FDR)][1:10]
  top_low  <- d[sig_class == "Low-risk sensitive"][order(FDR)][1:10]
  to_label <- rbind(top_high, top_low)
  ggplot(d, aes(x = delta_median, y = neg_log10_fdr, color = sig_class)) +
    geom_point(alpha = 0.7, size = 1.6) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
    geom_text_repel(data = to_label, aes(label = drug_clean),
                    size = 2.6, max.overlaps = 25,
                    segment.size = 0.2, color = "black") +
    scale_color_manual(values = c("High-risk sensitive" = "#E63946",
                                  "Low-risk sensitive"  = "#2E86AB",
                                  "NS" = "grey75"),
                       name = NULL) +
    labs(x = "delta median IC50 (High - Low)",
         y = "-log10(FDR)",
         title = "Differential drug sensitivity (top 20 labelled)") +
    theme_cowplot(11) +
    theme(legend.position = "top",
          plot.title = element_text(size = 11, face = "bold"))
}

# =========================================================
# Panel B: ranked top differential drug lollipop
# top 12 high-risk + top 12 low-risk sensitive, ordered by delta_median
# =========================================================
make_panelB <- function() {
  d <- copy(diff)
  d[, drug_clean := clean_name(drug)]
  top_hr <- d[sensitivity_group == "High-risk sensitive"][order(delta_median)][1:12]
  top_lr <- d[sensitivity_group == "Low-risk sensitive"][order(-delta_median)][1:12]
  rk <- rbind(top_hr, top_lr)
  rk[, drug_clean := factor(drug_clean, levels = drug_clean[order(delta_median)])]
  ggplot(rk, aes(x = delta_median, y = drug_clean, color = sensitivity_group)) +
    geom_segment(aes(x = 0, xend = delta_median, yend = drug_clean), linewidth = 0.7) +
    geom_point(size = 3) +
    scale_color_manual(values = c("High-risk sensitive" = "#E63946",
                                  "Low-risk sensitive"  = "#2E86AB"),
                       name = NULL) +
    geom_vline(xintercept = 0, color = "grey60") +
    labs(x = "delta median IC50 (High - Low)", y = NULL,
         title = "Top differential drugs (ranked by delta IC50)") +
    theme_cowplot(10) +
    theme(legend.position = "top",
          axis.text.y = element_text(size = 8.5),
          plot.title = element_text(size = 11, face = "bold"))
}

# =========================================================
# Panel C: top 6 high-risk sensitive boxplots
# =========================================================
make_panelC <- function() {
  top_hr <- diff[sensitivity_group == "High-risk sensitive"][order(p_value)][1:6, drug]
  sub <- melt(pred[, c("sample_id","risk_group", top_hr), with = FALSE],
              id.vars = c("sample_id","risk_group"),
              variable.name = "drug", value.name = "ic50")
  sub[, drug := factor(drug, levels = top_hr, labels = clean_name(top_hr))]
  ggplot(sub, aes(x = risk_group, y = ic50, fill = risk_group)) +
    geom_boxplot(outlier.size = 0.4, width = 0.65, alpha = 0.85) +
    facet_wrap(~drug, scales = "free_y", nrow = 2) +
    scale_fill_manual(values = risk_colors) +
    labs(x = NULL, y = "Predicted IC50", fill = "Risk",
         title = "Top high-risk sensitive drugs (lower IC50 in high risk)") +
    theme_cowplot(11) +
    theme(legend.position = "top",
          plot.title = element_text(size = 11, face = "bold"),
          strip.text = element_text(face = "bold", size = 9))
}

# =========================================================
# Panel D: top 6 low-risk sensitive boxplots
# =========================================================
make_panelD <- function() {
  top_lr <- diff[sensitivity_group == "Low-risk sensitive"][order(p_value)][1:6, drug]
  sub <- melt(pred[, c("sample_id","risk_group", top_lr), with = FALSE],
              id.vars = c("sample_id","risk_group"),
              variable.name = "drug", value.name = "ic50")
  sub[, drug := factor(drug, levels = top_lr, labels = clean_name(top_lr))]
  ggplot(sub, aes(x = risk_group, y = ic50, fill = risk_group)) +
    geom_boxplot(outlier.size = 0.4, width = 0.65, alpha = 0.85) +
    facet_wrap(~drug, scales = "free_y", nrow = 2) +
    scale_fill_manual(values = risk_colors) +
    labs(x = NULL, y = "Predicted IC50", fill = "Risk",
         title = "Top low-risk sensitive drugs (lower IC50 in low risk)") +
    theme_cowplot(11) +
    theme(legend.position = "top",
          plot.title = element_text(size = 11, face = "bold"),
          strip.text = element_text(face = "bold", size = 9))
}

# ---- Build
pA <- make_panelA()
pB <- make_panelB()
pC <- make_panelC()
pD <- make_panelD()

# ---- Individual
ggsave(file.path(FIG_DIR, "Block24_panel_A_volcano.png"), pA,
       width = 9, height = 6.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block24_panel_B_ranked_lollipop.png"), pB,
       width = 8, height = 8, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block24_panel_C_high_risk_sensitive_box.png"), pC,
       width = 11, height = 6, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block24_panel_D_low_risk_sensitive_box.png"), pD,
       width = 11, height = 6, dpi = 600, bg = "white")

# ---- Master: row1 = A | B; row2 = C; row3 = D
row1 <- plot_grid(pA, pB, ncol = 2, rel_widths = c(1, 0.95),
                  labels = c("A","B"), label_size = 14)
master <- plot_grid(row1, pC, pD, ncol = 1,
                    rel_heights = c(1.1, 1, 1),
                    labels = c("","C","D"), label_size = 14)

ggsave(file.path(FIG_DIR, "Block24_master_clean.png"),
       master, width = 16, height = 17, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block24_master_clean.pdf"),
       master, width = 16, height = 17, bg = "white")

cat("[Block24] done.\n")
