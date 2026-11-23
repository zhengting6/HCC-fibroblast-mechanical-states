#!/usr/bin/env Rscript
# replot_block28.R
# Re-generates Block28 (gene expression distribution: scRNA + Monocle + Spatial)
# master + individual panels from pre-computed TSVs. Does NOT rerun analyses.

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(data.table)
  library(grid)
  library(gridExtra)
  library(scales)
  library(RColorBrewer)
  library(viridis)
})

find_project_root <- function() {
  start <- tryCatch({
    args <- commandArgs(trailingOnly = FALSE)
    f <- sub("--file=", "", args[grep("^--file=", args)])
    if (length(f) > 0) dirname(normalizePath(f)) else getwd()
  }, error = function(e) getwd())
  d <- start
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

BLOCK_DIR <- file.path(PROJECT_ROOT, "results", "block28_gene_expression_distribution")
DATA_DIR  <- file.path(BLOCK_DIR, "data")
FIG_DIR   <- file.path(BLOCK_DIR, "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

GENES <- as.character(read.delim(
  file.path(PROJECT_ROOT, "results", "block15_101_machine_learning", "data", "block15_final_model_features.tsv"),
  stringsAsFactors = FALSE
)$gene_symbol)
gene_colours <- setNames(brewer.pal(4, "Dark2"), GENES)

theme_pub <- theme_cowplot(10) +
  theme(plot.title = element_text(size = 11, face = "bold"),
        axis.title = element_text(size = 10),
        legend.title = element_text(size = 9),
        legend.text = element_text(size = 8),
        strip.background = element_rect(fill = "grey90"))

p_to_stars <- function(p) {
  if (is.na(p)) return("ns")
  if (p < 1e-4) return("****")
  if (p < 1e-3) return("***")
  if (p < 1e-2) return("**")
  if (p < 0.05) return("*")
  "ns"
}

# ============================================================
# Load
# ============================================================
sc_expr  <- fread(file.path(DATA_DIR, "block28_gene_expression_by_cell.tsv"))
ct_sum   <- fread(file.path(DATA_DIR, "block28_celltype_summary.tsv"))
stat_tab <- fread(file.path(DATA_DIR, "block28_statistical_tests.tsv"))
mono_pt  <- fread(file.path(DATA_DIR, "block28_monocle_pseudotime.tsv"))
mono_gs  <- fread(file.path(DATA_DIR, "block28_monocle_pseudotime_gene_stats.tsv"))
fib_pt   <- fread(file.path(DATA_DIR, "block28_fibroblast_pseudotime_expression.tsv"))
sp_slice <- fread(file.path(DATA_DIR, "block28_seurat_spatialfeatureplot_slice_summary.tsv"))

# ============================================================
# Panel A: HCC vs Control violin (4 genes)
# ============================================================
sc_long <- melt(sc_expr,
                id.vars = c("cell_id", "condition", "celltype", "MechanicalState"),
                measure.vars = paste0(GENES, "_log"),
                variable.name = "gene", value.name = "expr")
sc_long[, gene := sub("_log$", "", gene)]
sc_long[, gene := factor(gene, levels = GENES)]
sc_long[, condition := factor(condition, levels = c("Control", "HCC"))]

stat_hcc <- stat_tab[comparison == "HCC_vs_Control"]
stat_hcc[, label := vapply(p_value, p_to_stars, character(1))]

pA <- ggplot(sc_long, aes(x = condition, y = expr, fill = condition)) +
  geom_violin(scale = "width", trim = TRUE, alpha = 0.8) +
  geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
  facet_wrap(~ gene, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = c("Control" = "#4DBBD5", "HCC" = "#E64B35"),
                    guide = "none") +
  geom_text(data = stat_hcc, aes(x = 1.5, y = Inf, label = label),
            inherit.aes = FALSE, vjust = 1.5, size = 3) +
  labs(title = "scRNA expression: HCC vs Control",
       x = NULL, y = "log1p expression") +
  theme_pub

ggsave(file.path(FIG_DIR, "Block28_panel_A_scrna_HCC_vs_Control.png"), pA,
       width = 9, height = 3.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block28_panel_A_scrna_HCC_vs_Control.pdf"), pA,
       width = 9, height = 3.5)

# ============================================================
# Panel B: Cell-type dotplot (mean expression + pct expressed)
# ============================================================
ct <- ct_sum[group_type == "celltype"]
ct_long <- melt(ct, id.vars = c("group", "n_cells"),
                measure.vars = c(
                  paste0(GENES, "_mean_log1p"),
                  paste0(GENES, "_pct_expressed")),
                variable.name = "metric", value.name = "value")
ct_long[, gene := sub("_(mean_log1p|pct_expressed)$", "", metric)]
ct_long[, type := ifelse(grepl("mean_log1p", metric), "mean", "pct")]
ct_wide <- dcast(ct_long, group + gene ~ type, value.var = "value")
ct_wide[, gene := factor(gene, levels = GENES)]

pB <- ggplot(ct_wide, aes(x = gene, y = group, size = pct, colour = mean)) +
  geom_point() +
  scale_size_continuous(name = "% expressed", range = c(1, 8),
                        limits = c(0, 100)) +
  scale_colour_viridis_c(option = "C", name = "Mean log1p") +
  labs(title = "Per cell-type expression (dotplot)",
       x = NULL, y = NULL) +
  theme_pub

ggsave(file.path(FIG_DIR, "Block28_panel_B_celltype_dotplot.png"), pB,
       width = 6.5, height = 4.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block28_panel_B_celltype_dotplot.pdf"), pB,
       width = 6.5, height = 4.5)

# ============================================================
# Panel C: Mechanical state (HMS/MMS/LMS) violin (fibroblast)
# ============================================================
# 严谨统计：
#   - facet 标题旁标 Kruskal-Wallis 整体三组 p 值
#   - 用 ggpubr::stat_compare_means + comparisons 自动加 3 对 pairwise Wilcoxon brackets
#     (LMS-MMS, MMS-HMS, LMS-HMS) 每对单独显示星号
ms_cells <- sc_expr[MechanicalState %in% c("HMS", "MMS", "LMS")]
ms_long <- melt(ms_cells,
                id.vars = c("cell_id", "MechanicalState"),
                measure.vars = paste0(GENES, "_log"),
                variable.name = "gene", value.name = "expr")
ms_long[, gene := sub("_log$", "", gene)]
ms_long[, gene := factor(gene, levels = GENES)]
ms_long[, MechanicalState := factor(MechanicalState,
                                    levels = c("LMS","MMS","HMS"))]

stat_ms <- stat_tab[comparison == "HMS_MMS_LMS"]
# 把 KW p 值并入 facet 标题
stat_ms[, kw_lab := sprintf("%s (KW p = %s)", gene,
                            ifelse(p_value < 0.001, formatC(p_value, format="e", digits=2),
                                   sprintf("%.3f", p_value)))]
gene_to_kw <- setNames(stat_ms$kw_lab, stat_ms$gene)
ms_long[, gene_facet := factor(gene_to_kw[as.character(gene)],
                               levels = gene_to_kw[GENES])]

suppressPackageStartupMessages(library(ggpubr))

pair_comps <- list(c("LMS","MMS"), c("MMS","HMS"), c("LMS","HMS"))

pC <- ggplot(ms_long, aes(x = MechanicalState, y = expr, fill = MechanicalState)) +
  geom_violin(scale = "width", trim = TRUE, alpha = 0.8) +
  geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
  facet_wrap(~ gene_facet, nrow = 1, scales = "free_y") +
  ggpubr::stat_compare_means(
    comparisons = pair_comps,
    method = "wilcox.test",
    label = "p.signif",
    size = 3, tip.length = 0.012, bracket.size = 0.35,
    vjust = 0.4,
    symnum.args = list(
      cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1),
      symbols = c("****","***","**","*","ns")
    )
  ) +
  scale_fill_brewer(palette = "Set2", guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  labs(title = "Fibroblast mechanical states (pairwise Wilcoxon brackets; KW p in facet title)",
       x = NULL, y = "log1p expression") +
  theme_pub

ggsave(file.path(FIG_DIR, "Block28_panel_C_mechstate_violin.png"), pC,
       width = 9, height = 3.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block28_panel_C_mechstate_violin.pdf"), pC,
       width = 9, height = 3.5)

# ============================================================
# Panel D: Monocle pseudotime expression curves (4 genes)
# ============================================================
mono_long <- melt(mono_pt,
                  id.vars = c("cell_id", "Pseudotime", "State", "MechanicalState"),
                  measure.vars = paste0(GENES, "_log1p"),
                  variable.name = "gene", value.name = "expr")
mono_long[, gene := sub("_log1p$", "", gene)]
mono_long[, gene := factor(gene, levels = GENES)]

pD <- ggplot(mono_long, aes(x = Pseudotime, y = expr)) +
  geom_point(alpha = 0.12, size = 0.4, colour = "grey60") +
  geom_smooth(aes(colour = gene), method = "loess", span = 0.5,
              se = TRUE, linewidth = 0.9) +
  facet_wrap(~ gene, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = gene_colours, guide = "none") +
  labs(title = "Monocle pseudotime expression (fibroblast HMS/MMS/LMS)",
       x = "Pseudotime", y = "log1p expression") +
  theme_pub

ggsave(file.path(FIG_DIR, "Block28_panel_D_monocle_expression_curves.png"), pD,
       width = 9, height = 3.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block28_panel_D_monocle_expression_curves.pdf"), pD,
       width = 9, height = 3.5)

# ============================================================
# Panel E: Monocle gene-stats table (Spearman pseudotime + KW state)
# ============================================================
gs <- mono_gs[gene %in% GENES]
gs_tab <- gs[, .(Gene = gene,
                 Spearman_rho = sprintf("%.3f", spearman_rho_pseudotime),
                 Spearman_p = sprintf("%.2g", spearman_p_value),
                 KW_stat = sprintf("%.2f", kruskal_state_statistic),
                 KW_p = sprintf("%.2g", kruskal_state_p_value),
                 n_cells = n_cells)]
tbl_theme <- ttheme_default(
  core    = list(fg_params = list(cex = 0.8)),
  colhead = list(fg_params = list(cex = 0.85, fontface = "bold"),
                 bg_params = list(fill = "grey85")))
pE_grob <- arrangeGrob(
  textGrob("Monocle pseudotime statistics",
           gp = gpar(fontsize = 11, fontface = "bold")),
  tableGrob(gs_tab, rows = NULL, theme = tbl_theme),
  ncol = 1, heights = unit.c(unit(1.2, "lines"), unit(1, "null")))
ggsave(file.path(FIG_DIR, "Block28_panel_E_monocle_stats_table.png"), pE_grob,
       width = 7, height = 3.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block28_panel_E_monocle_stats_table.pdf"), pE_grob,
       width = 7, height = 3.5)
pE <- ggdraw() + draw_grob(pE_grob)

# ============================================================
# Panel F: Spatial slice summary - per-slice mean expression heatmap
# ============================================================
sp_long <- melt(sp_slice,
                id.vars = c("slice", "condition", "n_spots"),
                measure.vars = paste0(GENES, "_mean_SCT_data"),
                variable.name = "gene", value.name = "mean_expr")
sp_long[, gene := sub("_mean_SCT_data$", "", gene)]
sp_long[, gene := factor(gene, levels = GENES)]
sp_long[, slice := factor(slice, levels = sp_slice[order(condition, slice), slice])]

pF <- ggplot(sp_long, aes(x = gene, y = slice, fill = mean_expr)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", mean_expr)), size = 2.6) +
  facet_grid(condition ~ ., scales = "free_y", space = "free_y") +
  scale_fill_viridis_c(option = "D", name = "Mean SCT") +
  labs(title = "Spatial transcriptomics (Seurat): per-slice mean expression",
       x = NULL, y = NULL) +
  theme_pub +
  theme(panel.grid = element_blank(), axis.ticks = element_blank())

ggsave(file.path(FIG_DIR, "Block28_panel_F_spatial_slice_heatmap.png"), pF,
       width = 6.5, height = 5.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block28_panel_F_spatial_slice_heatmap.pdf"), pF,
       width = 6.5, height = 5.5)

# ============================================================
# Panel G: Spatial pct-detected by condition
# ============================================================
sp_pct <- melt(sp_slice,
               id.vars = c("slice", "condition"),
               measure.vars = paste0(GENES, "_pct_detected"),
               variable.name = "gene", value.name = "pct")
sp_pct[, gene := sub("_pct_detected$", "", gene)]
sp_pct[, gene := factor(gene, levels = GENES)]

pG <- ggplot(sp_pct, aes(x = gene, y = pct, fill = condition)) +
  geom_boxplot(alpha = 0.85, outlier.size = 0.8) +
  geom_jitter(aes(colour = condition), width = 0.18, size = 1.3, alpha = 0.7) +
  scale_fill_manual(values = c("Control" = "#4DBBD5", "HCC" = "#E64B35")) +
  scale_colour_manual(values = c("Control" = "#225f7a", "HCC" = "#8a2a18"),
                      guide = "none") +
  labs(title = "Spatial % spots detected per slice (HCC vs Control)",
       x = NULL, y = "% spots detected", fill = NULL) +
  theme_pub + theme(legend.position = "top")

ggsave(file.path(FIG_DIR, "Block28_panel_G_spatial_pct_detected.png"), pG,
       width = 6.5, height = 4, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block28_panel_G_spatial_pct_detected.pdf"), pG,
       width = 6.5, height = 4)

# ============================================================
# Master figure (clean) - all panels A..G
# ============================================================
row1 <- plot_grid(pA, labels = "A", label_size = 14)
row2 <- plot_grid(pB, pC, ncol = 2, labels = c("B", "C"), label_size = 14,
                  rel_widths = c(0.85, 1))
row3 <- plot_grid(pD, labels = "D", label_size = 14)
row4 <- plot_grid(pE, pF, pG, ncol = 3, labels = c("E", "F", "G"),
                  label_size = 14, rel_widths = c(1, 1, 1))

title_g <- ggdraw() +
  draw_label(paste0("Block28  Expression distribution of ", paste(GENES, collapse = "/"), " across scRNA, Monocle pseudotime, and Visium spatial"),
             fontface = "bold", size = 13) +
  draw_label("scRNA n=69,452 cells | Monocle fibroblast n=2,182 (HMS/MMS/LMS) | Spatial 12 slices",
             y = 0.2, size = 9, colour = "grey30")

master <- plot_grid(title_g, row1, row2, row3, row4, ncol = 1,
                    rel_heights = c(0.06, 1, 1, 1, 1.2))

ggsave(file.path(FIG_DIR, "Block28_master_clean.png"), master,
       width = 15, height = 18, dpi = 600, bg = "white", limitsize = FALSE)
ggsave(file.path(FIG_DIR, "Block28_master_clean.pdf"), master,
       width = 15, height = 18, limitsize = FALSE)

cat("Block28 replot done. Outputs in:", FIG_DIR, "\n")
