#!/usr/bin/env Rscript
# Block22 replot: immune checkpoint + TIP 7-step cancer-immunity cycle
# Panels: A checkpoint differential bar, B top checkpoint boxplots,
#         C checkpoint-risk Spearman correlation,
#         D TIP 7-step cycle boxplots, E TIP cycle delta summary

suppressPackageStartupMessages({
  library(ggplot2); library(cowplot); library(data.table)
  library(tidyr); library(dplyr); library(patchwork)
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

BLOCK_DIR <- file.path(PROJECT_ROOT, "results", "block22_immunotherapy_analysis")
DATA_DIR  <- file.path(BLOCK_DIR, "data")
FIG_DIR   <- file.path(BLOCK_DIR, "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

risk_colors <- c(Low = "#2E86AB", High = "#E63946")

cp_long  <- fread(file.path(DATA_DIR, "block22_checkpoint_expression_long.tsv"))
cp_stats <- fread(file.path(DATA_DIR, "block22_checkpoint_differential_stats.tsv"))
cp_corr  <- fread(file.path(DATA_DIR, "block22_differential_checkpoint_risk_score_spearman.tsv"))
tip_scores <- fread(file.path(DATA_DIR, "block22_tip_7step_cancer_immunity_cycle_scores.tsv"))
tip_stats  <- fread(file.path(DATA_DIR, "block22_tip_7step_cancer_immunity_cycle_stats.tsv"))

cp_long[, risk_group := factor(risk_group, levels = c("Low","High"))]

# =========================================================
# Panel A: checkpoint differential bar
# =========================================================
make_panelA <- function() {
  d <- copy(cp_stats)
  d[, gene_symbol := factor(gene_symbol, levels = gene_symbol[order(diff)])]
  d[, sig_color := ifelse(p_value < 0.001, "***",
                    ifelse(p_value < 0.01, "**",
                    ifelse(p_value < 0.05, "*", "ns")))]
  ggplot(d, aes(x = gene_symbol, y = diff, fill = diff > 0)) +
    geom_col(width = 0.75, alpha = 0.9) +
    geom_text(aes(label = sig_color, hjust = ifelse(diff > 0, -0.1, 1.1)), size = 3) +
    coord_flip() +
    scale_fill_manual(values = c(`TRUE` = "#E63946", `FALSE` = "#2E86AB"),
                      labels = c("Higher in low risk","Higher in high risk"),
                      name = NULL) +
    labs(x = NULL, y = "delta median expression (High - Low)",
         title = "Checkpoint differential expression") +
    theme_cowplot(11) +
    theme(legend.position = "top",
          axis.text.y = element_text(size = 9),
          plot.title = element_text(size = 11, face = "bold"))
}

# =========================================================
# Panel B: top checkpoint boxplots (top 8 by |diff|)
# =========================================================
make_panelB <- function() {
  top_cp <- cp_stats[order(-abs(diff))][1:8, gene_symbol]
  sub <- cp_long[gene_symbol %in% top_cp]
  sub[, gene_symbol := factor(gene_symbol, levels = top_cp)]
  ggplot(sub, aes(x = risk_group, y = expression, fill = risk_group)) +
    geom_boxplot(outlier.size = 0.4, width = 0.65, alpha = 0.85) +
    facet_wrap(~gene_symbol, scales = "free_y", nrow = 2) +
    scale_fill_manual(values = risk_colors) +
    labs(x = NULL, y = "log2 expression", fill = "Risk",
         title = "Top differential checkpoint genes") +
    theme_cowplot(11) +
    theme(legend.position = "top",
          strip.text = element_text(face = "bold", size = 9.5),
          plot.title = element_text(size = 11, face = "bold"))
}

# =========================================================
# Panel C: checkpoint-risk Spearman correlation bar
# =========================================================
make_panelC <- function() {
  d <- copy(cp_corr)
  d[, checkpoint_gene := factor(checkpoint_gene, levels = checkpoint_gene[order(rho)])]
  ggplot(d, aes(x = checkpoint_gene, y = rho, fill = rho)) +
    geom_col(width = 0.75) +
    geom_text(aes(label = star), hjust = ifelse(d$rho >= 0, -0.2, 1.2), size = 3) +
    coord_flip() +
    scale_fill_gradient2(low = "#2E86AB", mid = "white", high = "#E63946",
                         midpoint = 0, name = "Spearman rho") +
    labs(x = NULL, y = "Spearman rho with risk score",
         title = "Checkpoint vs risk score correlation") +
    theme_cowplot(11) +
    theme(axis.text.y = element_text(size = 8.5),
          plot.title = element_text(size = 11, face = "bold"))
}

# =========================================================
# Panel D: TIP 7-step cycle boxplots
# =========================================================
build_tip_long <- function() {
  sample_cols <- setdiff(colnames(tip_scores), c("step","step_label"))
  tl <- melt(tip_scores, id.vars = c("step","step_label"),
             measure.vars = sample_cols,
             variable.name = "sample_id", value.name = "score")
  sample_risk <- unique(cp_long[, .(sample_id, risk_group)])
  tl <- merge(tl, sample_risk, by = "sample_id")
  tl[, risk_group := factor(risk_group, levels = c("Low","High"))]
  tl[, step_label := factor(step_label, levels = unique(tip_scores$step_label))]
  tl
}
make_panelD <- function() {
  tip_long <- build_tip_long()
  s <- copy(tip_stats)
  s[, star := ifelse(fdr < 0.001, "***",
              ifelse(fdr < 0.01, "**",
              ifelse(fdr < 0.05, "*", "ns")))]
  step_star <- setNames(s$star, s$step_display)
  tip_long[, facet_lbl := paste0(step_label, " (", step_star[as.character(step_label)], ")")]
  tip_long[, facet_lbl := factor(facet_lbl, levels = unique(facet_lbl[order(step)]))]
  ggplot(tip_long, aes(x = risk_group, y = score, fill = risk_group)) +
    geom_boxplot(outlier.size = 0.4, width = 0.65, alpha = 0.85) +
    facet_wrap(~facet_lbl, scales = "free_y", nrow = 2) +
    scale_fill_manual(values = risk_colors) +
    labs(x = NULL, y = "TIP ssGSEA score", fill = "Risk",
         title = "Cancer-Immunity Cycle (TIP) by risk group") +
    theme_cowplot(11) +
    theme(legend.position = "top",
          plot.title = element_text(size = 11, face = "bold"),
          strip.text = element_text(face = "bold", size = 8.5))
}

# =========================================================
# Panel E: TIP cycle delta summary bar
# =========================================================
make_panelE <- function() {
  d <- copy(tip_stats)
  d[, star := ifelse(fdr < 0.001, "***",
              ifelse(fdr < 0.01, "**",
              ifelse(fdr < 0.05, "*", "ns")))]
  d[, step_display := factor(step_display, levels = step_display[order(step)])]
  ggplot(d, aes(x = step_display, y = diff, fill = diff > 0)) +
    geom_col(width = 0.7, alpha = 0.9) +
    geom_text(aes(label = star, vjust = ifelse(diff >= 0, -0.4, 1.3)), size = 3.2) +
    scale_fill_manual(values = c(`TRUE` = "#E63946", `FALSE` = "#2E86AB"),
                      labels = c("Higher in low risk","Higher in high risk"),
                      name = NULL) +
    labs(x = NULL, y = "delta TIP score (High - Low)",
         title = "Cycle step shift between risk groups") +
    theme_cowplot(11) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8.5),
          legend.position = "top",
          plot.title = element_text(size = 11, face = "bold"))
}

# ---- Build
pA <- make_panelA()
pB <- make_panelB()
pC <- make_panelC()
pD <- make_panelD()
pE <- make_panelE()

# ---- Individual panels
ggsave(file.path(FIG_DIR, "Block22_panel_A_checkpoint_diff_bar.png"), pA,
       width = 7.5, height = 7, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block22_panel_B_checkpoint_top_boxplots.png"), pB,
       width = 11, height = 6, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block22_panel_C_checkpoint_risk_spearman.png"), pC,
       width = 7, height = 7, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block22_panel_D_tip_cycle_boxplots.png"), pD,
       width = 13, height = 6.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block22_panel_E_tip_cycle_delta.png"), pE,
       width = 8, height = 5, dpi = 600, bg = "white")

# ---- Master: row1 = A | C ; row2 = B (wide); row3 = D (wide); row4 = E
row1 <- plot_grid(pA + theme(legend.position = "none"),
                  pC, ncol = 2, rel_widths = c(1, 1),
                  labels = c("A","C"), label_size = 14)
master <- plot_grid(row1, pB, pD, pE, ncol = 1,
                    rel_heights = c(1.2, 0.95, 1.1, 0.75),
                    labels = c("","B","D","E"), label_size = 14)

ggsave(file.path(FIG_DIR, "Block22_master_clean.png"),
       master, width = 15, height = 22, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block22_master_clean.pdf"),
       master, width = 15, height = 22, bg = "white")

cat("[Block22] done.\n")
