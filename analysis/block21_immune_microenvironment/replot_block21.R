#!/usr/bin/env Rscript
# Block21 replot: master figure + individual panels
# Panels: A immune composition stacked bar, B differential CIBERSORT boxplots,
#         C ESTIMATE scores, D gene-cell correlation heatmap
# Reads existing data/*.tsv; does NOT rerun any analysis.

suppressPackageStartupMessages({
  library(ggplot2); library(cowplot); library(data.table)
  library(pheatmap); library(tidyr); library(dplyr); library(grid); library(patchwork)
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

BLOCK_DIR <- file.path(PROJECT_ROOT, "results", "block21_immune_microenvironment")
DATA_DIR  <- file.path(BLOCK_DIR, "data")
FIG_DIR   <- file.path(BLOCK_DIR, "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

risk_colors <- c(Low = "#2E86AB", High = "#E63946")

# ---- Load
frac    <- fread(file.path(DATA_DIR, "block21_cibersort_lm22_fractions.tsv"))
diff_df <- fread(file.path(DATA_DIR, "block21_cibersort_cell_diff.tsv"))
est     <- fread(file.path(DATA_DIR, "block21_estimate_scores_by_sample.tsv"))
corr    <- fread(file.path(DATA_DIR, "block21_gene_cibersort_cell_correlations.tsv"))
comp    <- fread(file.path(DATA_DIR, "block21_relative_immune_composition.tsv"))

sample_risk <- est[, .(sample_id, risk_group, risk_score)]
frac <- merge(frac, sample_risk[, .(sample_id, risk_group)], by = "sample_id")
sig_cells <- diff_df[p_value < 0.05, signature]

# =========================================================
# Panel A: immune composition stacked bar (samples ordered by risk score) + risk strip
# =========================================================
make_panelA <- function() {
  cell_cols <- setdiff(colnames(comp), "cell_type")
  long_comp <- melt(comp, id.vars = "cell_type",
                    variable.name = "sample_id", value.name = "abundance")
  long_comp <- merge(long_comp, sample_risk, by = "sample_id")
  ord <- sample_risk[order(risk_score), sample_id]
  long_comp[, sample_id := factor(sample_id, levels = ord)]
  # order cells by mean
  cell_order <- long_comp[, .(m = mean(abundance)), by = cell_type][order(-m), cell_type]
  long_comp[, cell_type := factor(cell_type, levels = cell_order)]

  pal <- colorRampPalette(c("#1f77b4","#ff7f0e","#2ca02c","#d62728","#9467bd",
                            "#8c564b","#e377c2","#7f7f7f","#bcbd22","#17becf",
                            "#aec7e8","#ffbb78","#98df8a","#ff9896","#c5b0d5",
                            "#c49c94","#f7b6d2","#c7c7c7","#dbdb8d","#9edae5",
                            "#393b79","#637939"))(length(cell_order))

  p_comp <- ggplot(long_comp, aes(x = sample_id, y = abundance, fill = cell_type)) +
    geom_col(width = 1) +
    scale_fill_manual(values = pal, guide = guide_legend(ncol = 2)) +
    labs(x = NULL, y = "Relative immune fraction",
         title = "CIBERSORT LM22 composition (samples ordered by risk score)") +
    theme_cowplot(10) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          legend.key.size = unit(0.32, "cm"),
          legend.text = element_text(size = 7),
          legend.title = element_blank(),
          plot.title = element_text(size = 11, face = "bold"))

  strip_df <- sample_risk[order(risk_score)]
  strip_df[, sample_id := factor(sample_id, levels = ord)]
  p_strip <- ggplot(strip_df, aes(x = sample_id, y = 1, fill = risk_group)) +
    geom_tile() +
    scale_fill_manual(values = risk_colors, name = "Risk") +
    labs(x = NULL, y = NULL) +
    theme_void() +
    theme(legend.position = "bottom",
          legend.key.size = unit(0.35, "cm"))

  p_comp / p_strip + plot_layout(heights = c(10, 1))
}

# =========================================================
# Panel B: differential CIBERSORT boxplots
# =========================================================
make_panelB <- function() {
  long_frac <- melt(frac, id.vars = c("sample_id","risk_group"),
                    measure.vars = sig_cells,
                    variable.name = "cell_type", value.name = "fraction")
  long_frac[, risk_group := factor(risk_group, levels = c("Low","High"))]
  sig_labels <- diff_df[signature %in% sig_cells,
                        .(cell_type = signature,
                          label = paste0(signature, "\np=", format.pval(p_value, digits=2, eps=1e-4)))]
  lab_map <- setNames(sig_labels$label, sig_labels$cell_type)
  long_frac[, cell_label := lab_map[as.character(cell_type)]]
  ggplot(long_frac, aes(x = risk_group, y = fraction, fill = risk_group)) +
    geom_boxplot(outlier.size = 0.5, width = 0.65, alpha = 0.85) +
    facet_wrap(~cell_label, scales = "free_y", nrow = 2) +
    scale_fill_manual(values = risk_colors) +
    labs(x = NULL, y = "CIBERSORT fraction", fill = "Risk",
         title = "Significant differential immune cell fractions") +
    theme_cowplot(11) +
    theme(strip.text = element_text(size = 8.5, face = "bold"),
          legend.position = "top",
          plot.title = element_text(size = 11, face = "bold"))
}

# =========================================================
# Panel C: ESTIMATE scores comparison
# =========================================================
make_panelC <- function() {
  est_long <- melt(est, id.vars = c("sample_id","risk_group"),
                   measure.vars = c("stromal","immune","estimate","tumor_purity"),
                   variable.name = "metric", value.name = "score")
  metric_lbl <- c(stromal = "Stromal score", immune = "Immune score",
                  estimate = "ESTIMATE score", tumor_purity = "Tumor purity")
  est_long[, metric := factor(metric_lbl[as.character(metric)], levels = unname(metric_lbl))]
  est_long[, risk_group := factor(risk_group, levels = c("Low","High"))]
  est_pvals <- est_long[, .(p = wilcox.test(score ~ risk_group)$p.value), by = metric]
  est_pvals[, label := paste0("p=", format.pval(p, digits=2, eps=1e-4))]
  ggplot(est_long, aes(x = risk_group, y = score, fill = risk_group)) +
    geom_boxplot(outlier.size = 0.5, width = 0.65, alpha = 0.85) +
    facet_wrap(~metric, scales = "free_y", nrow = 1) +
    geom_text(data = est_pvals, aes(x = 1.5, y = Inf, label = label),
              inherit.aes = FALSE, vjust = 1.4, size = 3) +
    scale_fill_manual(values = risk_colors) +
    labs(x = NULL, y = "Score", fill = "Risk",
         title = "ESTIMATE scores by risk group") +
    theme_cowplot(11) +
    theme(strip.text = element_text(size = 9.5, face = "bold"),
          legend.position = "none",
          plot.title = element_text(size = 11, face = "bold"))
}

# =========================================================
# Panel D: gene x cell correlation heatmap (rendered via pheatmap)
# =========================================================
make_panelD_grob <- function(fontsize = 7, fontsize_number = 6.5, main = "Prog. gene x immune cell rho") {
  cmat <- dcast(corr, gene_symbol ~ signature, value.var = "rho")
  gm <- as.matrix(cmat[, -1]); rownames(gm) <- cmat$gene_symbol
  gm <- t(gm)
  pmat <- dcast(corr, gene_symbol ~ signature, value.var = "p_value")
  pm <- as.matrix(pmat[, -1]); rownames(pm) <- pmat$gene_symbol
  pm <- t(pm)
  star <- ifelse(pm < 0.001, "***", ifelse(pm < 0.01, "**", ifelse(pm < 0.05, "*", "")))
  pheatmap(gm, color = colorRampPalette(c("#2166AC","white","#B2182B"))(100),
           display_numbers = star, number_color = "black",
           fontsize = fontsize, fontsize_number = fontsize_number,
           cluster_rows = TRUE, cluster_cols = FALSE,
           main = main, silent = TRUE)$gtable
}

# ---- Build panels
pA <- make_panelA()
pB <- make_panelB()
pC <- make_panelC()
pD_grob <- make_panelD_grob()

# ---- Individual panels
ggsave(file.path(FIG_DIR, "Block21_panel_A_immune_composition.png"),
       pA, width = 12, height = 5.2, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block21_panel_B_cibersort_diff_boxplots.png"),
       pB, width = 11, height = 5.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block21_panel_C_estimate_scores.png"),
       pC, width = 10, height = 3.8, dpi = 600, bg = "white")
png(file.path(FIG_DIR, "Block21_panel_D_gene_cell_corr_heatmap.png"),
    width = 1800, height = 3000, res = 300)
grid.newpage(); grid.draw(make_panelD_grob(fontsize = 9, fontsize_number = 8,
                                           main = "Prognostic gene x immune cell Spearman rho"))
dev.off()

# ---- Master: A on top (wide), B middle (wide), C+D bottom
row_top <- pA
row_mid <- pB
row_bot <- plot_grid(pC, pD_grob, ncol = 2, rel_widths = c(1.15, 1),
                     labels = c("C","D"), label_size = 14)
master <- plot_grid(row_top, row_mid, row_bot, ncol = 1,
                    rel_heights = c(1.0, 1.0, 1.05),
                    labels = c("A","B",""), label_size = 14)

ggsave(file.path(FIG_DIR, "Block21_master_clean.png"),
       master, width = 15, height = 16, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block21_master_clean.pdf"),
       master, width = 15, height = 16, bg = "white")

cat("[Block21] done. Figures in:", FIG_DIR, "\n")
