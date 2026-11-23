#!/usr/bin/env Rscript
# replot_block30.R
# Re-generates Block30 (Mendelian Randomization) master + individual panels
# from existing TSV outputs. Does NOT rerun MR.
# All MR results are null (OR ~1, p ~0.8-0.9) and LAMB1 had 0 eligible IVs.

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(data.table)
  library(grid)
  library(gridExtra)
  library(scales)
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
    parent <- dirname(d)
    if (parent == d) break
    d <- parent
  }
  stop("Cannot find project root")
}
PROJECT_ROOT <- find_project_root()
setwd(PROJECT_ROOT)
cat("PROJECT_ROOT =", PROJECT_ROOT, "\n")

BLOCK_DIR <- file.path(PROJECT_ROOT, "results", "block30_mendelian_randomization")
DATA_DIR  <- file.path(BLOCK_DIR, "data")
FIG_DIR   <- file.path(BLOCK_DIR, "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- Load data ----
mr_or  <- fread(file.path(DATA_DIR, "block30_mr_results_or.tsv"))
single <- fread(file.path(DATA_DIR, "block30_single_snp.tsv"))
loo    <- fread(file.path(DATA_DIR, "block30_leave_one_out.tsv"))
harm   <- fread(file.path(DATA_DIR, "block30_harmonised_data.tsv"))
het    <- fread(file.path(DATA_DIR, "block30_heterogeneity.tsv"))
ple    <- fread(file.path(DATA_DIR, "block30_pleiotropy_egger_intercept.tsv"))
stg    <- fread(file.path(DATA_DIR, "block30_steiger.tsv"))

genes_run <- unique(mr_or$id.exposure)
all_genes <- c("VEGFA", "LAMB1", "RAC1", "PLOD1")
genes_missing <- setdiff(all_genes, genes_run)
cat("Genes with MR results:", paste(genes_run, collapse=","),
    " | missing:", paste(genes_missing, collapse=","), "\n")

theme_pub <- theme_cowplot(11) +
  theme(plot.title = element_text(size = 12, face = "bold"),
        axis.title = element_text(size = 11),
        legend.title = element_text(size = 10),
        legend.text = element_text(size = 9),
        strip.background = element_rect(fill = "grey90"))

# =====================================================
# Panel A: OR forest plot
# =====================================================
mr_or[, method := factor(method, levels = c("Inverse variance weighted",
                                            "MR Egger","Weighted median",
                                            "Simple mode","Weighted mode"))]
mr_or[, gene := factor(id.exposure, levels = genes_run)]

pA <- ggplot(mr_or, aes(x = or, y = method, colour = method)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = or_lci95, xmax = or_uci95), orientation = "y",
                width = 0.25) +
  geom_point(size = 2.5) +
  facet_wrap(~ gene, ncol = 1, scales = "free_x") +
  scale_x_continuous(labels = function(x) format(x, digits = 6)) +
  scale_colour_brewer(palette = "Set1") +
  labs(title = "MR OR estimates (95% CI) per gene",
       x = "OR (HCC risk per SD exposure)", y = NULL) +
  theme_pub + theme(legend.position = "none")

ggsave(file.path(FIG_DIR, "Block30_panel_A_OR_forest.png"), pA,
       width = 7, height = 6.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block30_panel_A_OR_forest.pdf"), pA,
       width = 7, height = 6.5)

# =====================================================
# Panel B: Scatter SNP-exposure vs SNP-outcome
# =====================================================
harm[, gene := factor(id.exposure, levels = genes_run)]
ivw <- mr_or[method == "Inverse variance weighted",
             .(gene = factor(id.exposure, levels = genes_run), slope = b)]

pB <- ggplot(harm, aes(x = beta.exposure, y = beta.outcome)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_vline(xintercept = 0, colour = "grey70") +
  geom_errorbar(aes(ymin = beta.outcome - se.outcome,
                    ymax = beta.outcome + se.outcome),
                width = 0, colour = "grey60", alpha = 0.6) +
  geom_point(aes(colour = gene), size = 2) +
  geom_abline(data = ivw, aes(slope = slope, intercept = 0),
              colour = "red", linetype = "dashed") +
  facet_wrap(~ gene, scales = "free", ncol = 1) +
  scale_colour_brewer(palette = "Dark2") +
  labs(title = "SNP-exposure vs SNP-outcome (IVW slope dashed)",
       x = "SNP effect on exposure (eQTL beta)",
       y = "SNP effect on HCC outcome (beta)") +
  theme_pub + theme(legend.position = "none")

ggsave(file.path(FIG_DIR, "Block30_panel_B_scatter.png"), pB,
       width = 6.5, height = 6.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block30_panel_B_scatter.pdf"), pB,
       width = 6.5, height = 6.5)

# =====================================================
# Panel C: Single-SNP forest
# =====================================================
single_p <- single[!grepl("^All", SNP)]
single_p[, gene := factor(id.exposure, levels = genes_run)]
pC <- ggplot(single_p, aes(x = b, y = SNP)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = b - 1.96 * se, xmax = b + 1.96 * se),
                orientation = "y", width = 0.2, colour = "darkgreen") +
  geom_point(colour = "darkgreen", size = 1.4) +
  facet_wrap(~ gene, scales = "free", ncol = 3) +
  labs(title = "Single-SNP Wald-ratio estimates", x = "Beta", y = NULL) +
  theme_pub + theme(axis.text.y = element_text(size = 6))

ggsave(file.path(FIG_DIR, "Block30_panel_C_single_snp.png"), pC,
       width = 11, height = 6, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block30_panel_C_single_snp.pdf"), pC,
       width = 11, height = 6)

# =====================================================
# Panel D: Funnel plot (single-SNP beta vs 1/SE)
# =====================================================
single_p[, inv_se := 1/se]
ivw_b <- ivw
pD <- ggplot(single_p, aes(x = b, y = inv_se)) +
  geom_point(aes(colour = gene), size = 1.8, alpha = 0.8) +
  geom_vline(data = ivw_b, aes(xintercept = slope),
             colour = "red", linetype = "dashed") +
  facet_wrap(~ gene, scales = "free", ncol = 3) +
  scale_colour_brewer(palette = "Dark2", guide = "none") +
  labs(title = "Funnel plot (asymmetry indicates pleiotropy)",
       x = "Single-SNP beta", y = "1 / SE") +
  theme_pub

ggsave(file.path(FIG_DIR, "Block30_panel_D_funnel.png"), pD,
       width = 11, height = 5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block30_panel_D_funnel.pdf"), pD,
       width = 11, height = 5)

# =====================================================
# Panel E: Sensitivity / robustness table
# =====================================================
ivw_tab <- mr_or[method == "Inverse variance weighted",
                 .(Gene = id.exposure, nSNP = nsnp,
                   IVW_OR = sprintf("%.4f", or),
                   IVW_95CI = sprintf("%.4f-%.4f", or_lci95, or_uci95),
                   IVW_p = sprintf("%.3g", pval))]
het_tab <- het[method == "Inverse variance weighted",
               .(Gene = id.exposure, Het_Q_p = sprintf("%.3g", Q_pval))]
ple_tab <- ple[, .(Gene = id.exposure, Egger_intercept_p = sprintf("%.3g", pval))]
stg_tab <- stg[, .(Gene = id.exposure,
                   Steiger_correct = correct_causal_direction)]

sens <- Reduce(function(x, y) merge(x, y, by = "Gene", all = TRUE),
               list(ivw_tab, het_tab, ple_tab, stg_tab))
if (length(genes_missing) > 0) {
  missing_rows <- data.table(Gene = genes_missing,
                             nSNP = 0,
                             IVW_OR = "NA (no IV)",
                             IVW_95CI = "NA",
                             IVW_p = "NA",
                             Het_Q_p = "NA",
                             Egger_intercept_p = "NA",
                             Steiger_correct = NA)
  sens <- rbind(sens, missing_rows, fill = TRUE)
}
sens <- sens[match(all_genes, Gene)]

tbl_theme <- ttheme_default(
  core    = list(fg_params = list(cex = 0.75)),
  colhead = list(fg_params = list(cex = 0.75, fontface = "bold"),
                 bg_params = list(fill = "grey85"))
)
pE_grob <- arrangeGrob(
  textGrob("Sensitivity / robustness summary",
           gp = gpar(fontsize = 12, fontface = "bold")),
  tableGrob(sens, rows = NULL, theme = tbl_theme),
  ncol = 1, heights = unit.c(unit(1.2, "lines"), unit(1, "null")))

ggsave(file.path(FIG_DIR, "Block30_panel_E_sensitivity_table.png"), pE_grob,
       width = 11, height = 3.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block30_panel_E_sensitivity_table.pdf"), pE_grob,
       width = 11, height = 3.5)
pE <- ggdraw() + draw_grob(pE_grob)

# =====================================================
# Panel F: Leave-one-out
# =====================================================
loo[, gene := factor(id.exposure, levels = genes_run)]
loo_plot <- loo[!grepl("^All", SNP)]

pF <- ggplot(loo_plot, aes(x = b, y = SNP)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = b - 1.96 * se, xmax = b + 1.96 * se),
                orientation = "y", width = 0.2, colour = "steelblue") +
  geom_point(colour = "steelblue", size = 1.6) +
  facet_wrap(~ gene, scales = "free", ncol = 3) +
  labs(title = "Leave-one-out IVW estimates",
       x = "IVW beta (SNP excluded)", y = NULL) +
  theme_pub + theme(axis.text.y = element_text(size = 7))

ggsave(file.path(FIG_DIR, "Block30_panel_F_leave_one_out.png"), pF,
       width = 11, height = 6, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block30_panel_F_leave_one_out.pdf"), pF,
       width = 11, height = 6)

# =====================================================
# Panel G: Steiger directionality
# =====================================================
stg[, gene := factor(id.exposure, levels = all_genes)]
stg_long <- melt(stg, id.vars = c("gene"),
                 measure.vars = c("snp_r2.exposure", "snp_r2.outcome"),
                 variable.name = "side", value.name = "r2")
stg_long[, side := factor(side,
                          levels = c("snp_r2.exposure", "snp_r2.outcome"),
                          labels = c("Exposure SNP r2", "Outcome SNP r2"))]
pG <- ggplot(stg_long, aes(x = gene, y = r2, fill = side)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  scale_y_log10(labels = function(x) format(x, scientific = TRUE)) +
  scale_fill_brewer(palette = "Set2", name = NULL) +
  labs(title = "Steiger directionality: exposure r2 >> outcome r2 (correct direction)",
       x = NULL, y = "SNP r2 (log scale)") +
  theme_pub + theme(legend.position = "top")

ggsave(file.path(FIG_DIR, "Block30_panel_G_steiger_directionality.png"), pG,
       width = 7, height = 4, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block30_panel_G_steiger_directionality.pdf"), pG,
       width = 7, height = 4)

# =====================================================
# Master: all panels A-G
# =====================================================
row1 <- plot_grid(pA, pB, ncol = 2, labels = c("A", "B"),
                  label_size = 14, rel_widths = c(1, 1))
row2 <- plot_grid(pC, labels = "C", label_size = 14)
row3 <- plot_grid(pD, labels = "D", label_size = 14)
row4 <- plot_grid(pE, labels = "E", label_size = 14)
row5 <- plot_grid(pF, pG, ncol = 2, labels = c("F", "G"),
                  label_size = 14, rel_widths = c(1.4, 1))

title_g <- ggdraw() +
  draw_label("Block30  Mendelian Randomization: eQTLGen exposures -> HCC (ieu-b-4953)",
             fontface = "bold", size = 13) +
  draw_label("LAMB1 had 0 eligible IVs; OR ~1 (null) for VEGFA/RAC1/PLOD1 across IVW/MR-Egger/median/mode",
             y = 0.3, size = 9, colour = "grey30")

master <- plot_grid(title_g, row1, row2, row3, row4, row5,
                    ncol = 1, rel_heights = c(0.05, 1.6, 1.2, 1.0, 0.7, 1.2))

ggsave(file.path(FIG_DIR, "Block30_master_clean.png"), master,
       width = 15, height = 22, dpi = 600, bg = "white", limitsize = FALSE)
ggsave(file.path(FIG_DIR, "Block30_master_clean.pdf"), master,
       width = 15, height = 22, limitsize = FALSE)

cat("Block30 replot done. Outputs in:", FIG_DIR, "\n")
