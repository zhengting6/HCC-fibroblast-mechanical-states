#!/usr/bin/env Rscript
# Block23 replot: TMB + top20 mutation visualisations + prognostic gene mutation
# Panels: A TMB boxplot, B per-sample top20 oncoplot tile, C top20 mut freq by group,
#         D 4 prognostic gene mutation rates, E prognostic gene lollipop panel

suppressPackageStartupMessages({
  library(ggplot2); library(cowplot); library(data.table)
  library(tidyr); library(dplyr); library(scales); library(magick); library(patchwork)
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

BLOCK_DIR <- file.path(PROJECT_ROOT, "results", "block23_mutation_analysis")
DATA_DIR  <- file.path(BLOCK_DIR, "data")
FIG_DIR   <- file.path(BLOCK_DIR, "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

risk_colors <- c(Low = "#2E86AB", High = "#E63946")

tmb        <- fread(file.path(DATA_DIR, "block23_tmb_by_sample.tsv"))
top20_freq <- fread(file.path(DATA_DIR, "block23_top20_common_mutation_frequency_by_risk.tsv"))
prog       <- fread(file.path(DATA_DIR, "block23_prognostic_gene_somatic_mutation_rate.tsv"))
maf        <- fread(file.path(DATA_DIR, "block23_tcga_lihc_gdc_masked_maf_merged_for_block15_samples.tsv"))

tmb[, risk_group := factor(risk_group, levels = c("Low","High"))]

# =========================================================
# Panel A: TMB boxplot
# =========================================================
make_panelA <- function() {
  p_tmb <- wilcox.test(TMB ~ risk_group, data = tmb)$p.value
  ggplot(tmb, aes(x = risk_group, y = TMB, fill = risk_group)) +
    geom_violin(width = 0.85, alpha = 0.4, color = NA) +
    geom_boxplot(width = 0.32, outlier.size = 0.5, alpha = 0.9) +
    scale_y_continuous(trans = "log1p", breaks = c(0,1,2,5,10,20,50,100)) +
    scale_fill_manual(values = risk_colors) +
    annotate("text", x = 1.5, y = max(tmb$TMB) * 0.95,
             label = paste0("Wilcoxon p = ", format.pval(p_tmb, digits=2)),
             size = 3.5) +
    labs(x = NULL, y = "TMB (mutations / Mb, log1p)",
         title = "Tumor mutation burden") +
    theme_cowplot(11) +
    theme(legend.position = "none",
          plot.title = element_text(size = 11, face = "bold"))
}

# =========================================================
# Panel B: per-sample top20 oncoplot-style tile heatmap
# =========================================================
build_oncoplot_df <- function() {
  top20 <- unique(top20_freq$Hugo_Symbol)
  maf_top <- maf[Hugo_Symbol %in% top20]
  maf_top[, sample16 := substr(Tumor_Sample_Barcode, 1, 16)]
  maf_top <- maf_top[!is.na(risk_group) & risk_group %in% c("Low","High")]
  maf_top[, risk_group := factor(risk_group, levels = c("Low","High"))]
  non_silent <- c("Missense_Mutation","Nonsense_Mutation","Frame_Shift_Del","Frame_Shift_Ins",
                  "Splice_Site","In_Frame_Del","In_Frame_Ins","Translation_Start_Site",
                  "Nonstop_Mutation","Multi_Hit")
  vc_all <- unique(maf_top$Variant_Classification)
  maf_top[, VC := factor(Variant_Classification,
                         levels = c(non_silent, setdiff(vc_all, non_silent)))]
  setorder(maf_top, sample16, Hugo_Symbol, VC)
  mat_df <- maf_top[, .(VC = VC[1]), by = .(sample16, Hugo_Symbol, risk_group)]
  gene_order <- top20_freq[, .(rate = max(mutation_rate)), by = Hugo_Symbol][order(-rate), Hugo_Symbol]
  mat_df[, Hugo_Symbol := factor(Hugo_Symbol, levels = rev(gene_order))]
  sample_order_tab <- mat_df[, .(n = .N), by = .(sample16, risk_group)]
  setorder(sample_order_tab, risk_group, -n)
  mat_df[, sample16 := factor(sample16, levels = sample_order_tab$sample16)]
  attr(mat_df, "gene_order") <- gene_order
  mat_df
}
make_panelB <- function() {
  mat_df <- build_oncoplot_df()
  vc_levels <- levels(droplevels(mat_df$VC))
  vc_colors <- setNames(
    c("#3B82F6","#EF4444","#F59E0B","#10B981","#8B5CF6","#EC4899","#14B8A6",
      "#A3A3A3","#6366F1","#84CC16","#F97316","#22D3EE")[seq_along(vc_levels)],
    vc_levels)
  ggplot(mat_df, aes(x = sample16, y = Hugo_Symbol, fill = VC)) +
    geom_tile(color = NA) +
    facet_grid(. ~ risk_group, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = vc_colors, name = "Variant class") +
    labs(x = NULL, y = NULL, title = "Top-20 mutated genes per sample (Low vs High risk)") +
    theme_cowplot(10) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.y = element_text(size = 9),
          strip.background = element_rect(fill = "grey90"),
          strip.text = element_text(face = "bold"),
          legend.position = "right",
          legend.text = element_text(size = 8),
          legend.key.size = unit(0.35, "cm"),
          plot.title = element_text(size = 11, face = "bold"))
}

# =========================================================
# Panel C: top20 mutation frequency by risk group
# =========================================================
make_panelC <- function() {
  d <- copy(top20_freq)
  gene_order <- d[, .(rate = max(mutation_rate)), by = Hugo_Symbol][order(-rate), Hugo_Symbol]
  d[, risk_group := factor(risk_group, levels = c("Low","High"))]
  d[, Hugo_Symbol := factor(Hugo_Symbol, levels = gene_order)]
  ggplot(d, aes(x = Hugo_Symbol, y = mutation_rate, fill = risk_group)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7) +
    scale_fill_manual(values = risk_colors, name = "Risk") +
    labs(x = NULL, y = "Mutation rate (%)",
         title = "Top-20 mutation frequency by risk group") +
    theme_cowplot(10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
          legend.position = "top",
          plot.title = element_text(size = 11, face = "bold"))
}

# =========================================================
# Panel D: 4 prognostic gene mutation rates
# =========================================================
make_panelD <- function() {
  prog_long <- melt(prog, id.vars = "gene_symbol",
                    measure.vars = c("low_mutation_rate","high_mutation_rate"),
                    variable.name = "risk_group", value.name = "rate")
  prog_long[, risk_group := factor(ifelse(risk_group == "low_mutation_rate", "Low", "High"),
                                    levels = c("Low","High"))]
  prog_long[, gene_symbol := factor(gene_symbol, levels = c("VEGFA","LAMB1","RAC1","PLOD1"))]
  ggplot(prog_long, aes(x = gene_symbol, y = rate, fill = risk_group)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.65) +
    geom_text(aes(label = sprintf("%.2f%%", rate)),
              position = position_dodge(width = 0.8),
              vjust = -0.3, size = 2.8) +
    scale_fill_manual(values = risk_colors, name = "Risk") +
    ylim(0, max(prog_long$rate) * 1.25 + 0.5) +
    labs(x = NULL, y = "Somatic mutation rate (%)",
         title = "Four prognostic genes: somatic mutation rate") +
    theme_cowplot(11) +
    theme(legend.position = "top",
          plot.title = element_text(size = 11, face = "bold"))
}

# =========================================================
# Panel E: prognostic gene lollipop panel
# Build a 2x2 grid of per-gene Variant_Classification distributions.
# Uses MAF directly (no maftools dependency), showing for each prognostic gene
# the codon position of mutations vs variant class.
# =========================================================
make_panelE <- function() {
  genes <- c("VEGFA","LAMB1","RAC1","PLOD1")
  pe <- maf[Hugo_Symbol %in% genes]
  # Pick a codon-like x position: use HGVSp_Short numeric extraction or Start_Position normalised
  pe[, codon := suppressWarnings(as.numeric(gsub("[^0-9]","", HGVSp_Short)))]
  pe[is.na(codon), codon := suppressWarnings(as.numeric(gsub("[^0-9]","", Protein_position)))]
  pe <- pe[!is.na(codon)]
  if (nrow(pe) == 0) {
    return(ggplot() + theme_void() +
             annotate("text", x = 0.5, y = 0.5,
                      label = "No coding mutations parsable for prognostic genes",
                      size = 5))
  }
  vc_levels <- sort(unique(pe$Variant_Classification))
  vc_pal <- setNames(
    c("#EF4444","#3B82F6","#F59E0B","#10B981","#8B5CF6","#EC4899","#14B8A6","#A3A3A3")[seq_along(vc_levels)],
    vc_levels)
  agg <- pe[, .N, by = .(Hugo_Symbol, codon, Variant_Classification)]
  agg[, Hugo_Symbol := factor(Hugo_Symbol, levels = genes)]
  ggplot(agg, aes(x = codon, y = N, color = Variant_Classification)) +
    geom_segment(aes(xend = codon, y = 0, yend = N), linewidth = 0.6) +
    geom_point(aes(size = N)) +
    facet_wrap(~Hugo_Symbol, scales = "free", nrow = 2) +
    scale_color_manual(values = vc_pal, name = "Variant class") +
    scale_size_continuous(range = c(2, 5), guide = "none") +
    labs(x = "Protein position (codon)", y = "Mutation count",
         title = "Prognostic gene mutation lollipop") +
    theme_cowplot(11) +
    theme(legend.position = "right",
          strip.text = element_text(face = "bold", size = 10),
          plot.title = element_text(size = 11, face = "bold"))
}

# ---- Build
pA <- make_panelA()
pB <- make_panelB()
pC <- make_panelC()
pD <- make_panelD()
pE <- make_panelE()

# ---- Individual panels
ggsave(file.path(FIG_DIR, "Block23_panel_A_tmb_boxplot.png"), pA,
       width = 5, height = 4.2, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block23_panel_B_top20_oncoplot.png"), pB,
       width = 14, height = 6, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block23_panel_C_top20_freq_bygroup.png"), pC,
       width = 10, height = 4.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block23_panel_D_prognostic_mut_rate.png"), pD,
       width = 6, height = 4.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block23_panel_E_prognostic_lollipop.png"), pE,
       width = 12, height = 7, dpi = 600, bg = "white")

# ---- Master: row1 = A + D; row2 = B; row3 = C; row4 = E
row1 <- plot_grid(pA, pD, ncol = 2, rel_widths = c(1, 1.4),
                  labels = c("A","D"), label_size = 14)
master <- plot_grid(row1, pB, pC, pE, ncol = 1,
                    rel_heights = c(1, 1.5, 1.1, 1.5),
                    labels = c("","B","C","E"), label_size = 14)

ggsave(file.path(FIG_DIR, "Block23_master_clean.png"),
       master, width = 15, height = 20, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block23_master_clean.pdf"),
       master, width = 15, height = 20, bg = "white")

cat("[Block23] done.\n")
