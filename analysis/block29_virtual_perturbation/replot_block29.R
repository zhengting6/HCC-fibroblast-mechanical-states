#!/usr/bin/env Rscript
# replot_block29.R
# Re-generates Block29 (virtual perturbation: scTenifoldKnk + Geneformer)
# master + individual panels from existing TSV outputs. Does NOT rerun analyses.
# NOTE: scTenifoldKnk BH FDR is not significant for any gene; the volcano panels
# are labeled "exploratory".

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(data.table)
  library(grid)
  library(gridExtra)
  library(scales)
  library(ggrepel)
  library(RColorBrewer)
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

BLOCK_DIR <- file.path(PROJECT_ROOT, "results", "block29_virtual_perturbation")
DATA_DIR  <- file.path(BLOCK_DIR, "data")
ENRICH_DIR <- file.path(BLOCK_DIR, "enrichment")
FIG_DIR   <- file.path(BLOCK_DIR, "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

GENES <- c("VEGFA", "LAMB1", "RAC1", "PLOD1")
gene_colours <- setNames(brewer.pal(4, "Dark2"), GENES)

theme_pub <- theme_cowplot(10) +
  theme(plot.title = element_text(size = 11, face = "bold"),
        axis.title = element_text(size = 10),
        legend.title = element_text(size = 9),
        legend.text  = element_text(size = 8),
        strip.background = element_rect(fill = "grey90"))

# =====================================================
# Panels A-D: scTenifoldKnk volcano per target gene (exploratory)
# =====================================================
make_volcano <- function(gene) {
  f <- file.path(DATA_DIR, sprintf("block29_sctenifoldknk_%s_perturbed_genes.tsv", gene))
  if (!file.exists(f)) return(ggdraw() + draw_label(sprintf("%s data missing", gene)))
  d <- fread(f)
  setnames(d, old = "gene", new = "gene_symbol")
  d[, neglog10_padj := -log10(pmax(p.adj, 1e-300))]
  d[, score := FC]
  d[, sig := p.adj < 0.05]
  top_lab <- d[order(-abs(score))][1:8]

  ggplot(d, aes(x = score, y = neglog10_padj)) +
    geom_point(aes(colour = sig), size = 0.9, alpha = 0.7) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey50") +
    geom_text_repel(data = top_lab, aes(label = gene_symbol),
                    size = 2.5, max.overlaps = 12, segment.size = 0.2) +
    scale_colour_manual(values = c("FALSE" = "grey70", "TRUE" = "red"),
                        guide = "none") +
    labs(title = sprintf("%s scTenifoldKnk (exploratory: FDR n.s.)", gene),
         x = "Perturbation FC score",
         y = expression(-log[10]~"(BH adj. p)")) +
    theme_pub
}

panels_volc <- lapply(GENES, make_volcano)
names(panels_volc) <- GENES

for (i in seq_along(GENES)) {
  lab <- c("A","B","C","D")[i]
  ggsave(file.path(FIG_DIR, sprintf("Block29_panel_%s_%s_sctenifoldknk_volcano.png",
                                    lab, GENES[i])),
         panels_volc[[i]], width = 5, height = 4, dpi = 600, bg = "white")
  ggsave(file.path(FIG_DIR, sprintf("Block29_panel_%s_%s_sctenifoldknk_volcano.pdf",
                                    lab, GENES[i])),
         panels_volc[[i]], width = 5, height = 4)
}

# =====================================================
# Panel E: Top10 perturbation chi-square summary table / heatmap
# =====================================================
chisq <- fread(file.path(DATA_DIR, "block29_sctenifoldknk_chisq_summary.tsv"))
chisq[, gene := factor(gene, levels = GENES)]

# Heatmap of top10 names per target (membership matrix)
top10_list <- strsplit(chisq$top10, ",")
names(top10_list) <- as.character(chisq$gene)
all_top <- unique(unlist(top10_list))
mem <- data.table()
for (g in names(top10_list)) {
  mem <- rbind(mem, data.table(target = g, perturbed_gene = all_top,
                               in_top10 = all_top %in% top10_list[[g]]))
}
mem[, target := factor(target, levels = GENES)]
mem[, perturbed_gene := factor(perturbed_gene,
                               levels = names(sort(table(unlist(top10_list)),
                                                   decreasing = TRUE)))]

pE <- ggplot(mem, aes(x = target, y = perturbed_gene, fill = in_top10)) +
  geom_tile(colour = "white") +
  scale_fill_manual(values = c("FALSE" = "grey92", "TRUE" = "#E64B35"),
                    name = "In top10") +
  labs(title = "Top10 most-perturbed genes per virtual KO target",
       x = NULL, y = NULL) +
  theme_pub + theme(axis.text.y = element_text(size = 7),
                    panel.grid = element_blank())

ggsave(file.path(FIG_DIR, "Block29_panel_E_top_perturbation_signature.png"), pE,
       width = 5, height = 6.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block29_panel_E_top_perturbation_signature.pdf"), pE,
       width = 5, height = 6.5)

# =====================================================
# Panels F1-F4: GO/KEGG dotplot per target gene
# =====================================================
make_enrich <- function(gene) {
  parts <- list()
  for (cat in c("GO_BP", "GO_CC", "GO_MF", "KEGG")) {
    fp <- file.path(ENRICH_DIR, sprintf("block29_%s_%s.tsv", cat, gene))
    if (file.exists(fp)) {
      d <- tryCatch(fread(fp), error = function(e) NULL)
      if (!is.null(d) && nrow(d) > 0) {
        d <- d[order(p.adjust)][1:min(.N, 5)]
        d[, category := cat]
        parts[[cat]] <- d[, .(category,
                              term = Description,
                              count = Count,
                              fold = FoldEnrichment,
                              padj = p.adjust)]
      }
    }
  }
  if (length(parts) == 0) return(ggdraw() + draw_label(sprintf("%s: no enrichment", gene)))
  all <- rbindlist(parts, fill = TRUE)
  all[, term := factor(term, levels = rev(unique(term)))]
  ggplot(all, aes(x = fold, y = term, size = count, colour = -log10(padj))) +
    geom_point() +
    facet_grid(category ~ ., scales = "free_y", space = "free_y") +
    scale_colour_viridis_c(option = "C", name = expression(-log[10]~padj)) +
    scale_size_continuous(name = "Count", range = c(2, 6)) +
    labs(title = sprintf("%s top-10 GO/KEGG enrichment", gene),
         x = "Fold enrichment", y = NULL) +
    theme_pub + theme(strip.text.y = element_text(angle = 0, size = 8))
}

enrich_panels <- list()
for (i in seq_along(GENES)) {
  g <- GENES[i]; lab <- c("F1","F2","F3","F4")[i]
  pl <- make_enrich(g)
  enrich_panels[[g]] <- pl
  ggsave(file.path(FIG_DIR, sprintf("Block29_panel_%s_%s_top10_GO_KEGG_enrichment.png",
                                    lab, g)),
         pl, width = 7, height = 5, dpi = 600, bg = "white")
  ggsave(file.path(FIG_DIR, sprintf("Block29_panel_%s_%s_top10_GO_KEGG_enrichment.pdf",
                                    lab, g)),
         pl, width = 7, height = 5)
}

# =====================================================
# Panel G: Geneformer virtual KD mean cosine distance per target
# =====================================================
gf_sum <- fread(file.path(DATA_DIR, "block29_geneformer_perturbation.tsv"))
gf_sum[, gene := factor(gene, levels = GENES)]

pG <- ggplot(gf_sum, aes(x = gene, y = mean_cosine_dist, fill = gene)) +
  geom_col(width = 0.6, colour = "black") +
  geom_errorbar(aes(ymin = pmax(mean_cosine_dist - std_cosine_dist, 0),
                    ymax = mean_cosine_dist + std_cosine_dist),
                width = 0.15) +
  scale_fill_manual(values = gene_colours, guide = "none") +
  labs(title = "Geneformer virtual KD: mean cosine distance per target",
       x = NULL, y = "Mean cosine distance (KD vs WT)") +
  theme_pub

ggsave(file.path(FIG_DIR, "Block29_panel_G_geneformer_virtual_KD.png"), pG,
       width = 5, height = 4, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block29_panel_G_geneformer_virtual_KD.pdf"), pG,
       width = 5, height = 4)

# =====================================================
# Panel H: Cell-state sensitivity (functional state stratification)
# =====================================================
fs <- fread(file.path(DATA_DIR, "block29_geneformer_functional_state.tsv"))
fs[, gene := factor(gene, levels = GENES)]

pH <- ggplot(fs, aes(x = group, y = mean_cosine_dist, fill = gene)) +
  geom_col(position = position_dodge(width = 0.85), width = 0.8) +
  facet_wrap(~ stratify_by, scales = "free_x", nrow = 1) +
  scale_fill_manual(values = gene_colours, name = "Target") +
  labs(title = "Cell-state-stratified Geneformer KD sensitivity",
       x = NULL, y = "Mean cosine distance") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 8),
        legend.position = "top")

ggsave(file.path(FIG_DIR, "Block29_panel_H_cell_state_sensitivity.png"), pH,
       width = 9, height = 4.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block29_panel_H_cell_state_sensitivity.pdf"), pH,
       width = 9, height = 4.5)

# =====================================================
# Panels I1-I4: Geneformer rank-shift top genes per target
# =====================================================
make_rank <- function(gene) {
  fp <- file.path(DATA_DIR, sprintf("block29_geneformer_ranking_change_%s.tsv", gene))
  if (!file.exists(fp)) return(ggdraw() + draw_label(sprintf("%s rank shift missing", gene)))
  d <- fread(fp)
  d <- d[order(-mean_abs_rank_shift)][1:15]
  d[, gene_symbol := factor(gene, levels = rev(gene))]
  d[, is_target_chr := ifelse(as.character(is_target) %in% c("True","TRUE","T"),
                              "Target", "Other")]
  ggplot(d, aes(x = mean_abs_rank_shift, y = gene_symbol,
                fill = is_target_chr)) +
    geom_col() +
    scale_fill_manual(values = c("Other" = "grey60", "Target" = "#E64B35"),
                      name = NULL) +
    labs(title = sprintf("%s Geneformer top-15 rank shift", gene),
         x = "Mean |rank shift|", y = NULL) +
    theme_pub + theme(legend.position = "none",
                      axis.text.y = element_text(size = 7))
}

rank_panels <- list()
for (i in seq_along(GENES)) {
  g <- GENES[i]; lab <- c("I1","I2","I3","I4")[i]
  pl <- make_rank(g)
  rank_panels[[g]] <- pl
  ggsave(file.path(FIG_DIR, sprintf("Block29_panel_%s_%s_geneformer_rank_shift.png",
                                    lab, g)),
         pl, width = 5, height = 4.5, dpi = 600, bg = "white")
  ggsave(file.path(FIG_DIR, sprintf("Block29_panel_%s_%s_geneformer_rank_shift.pdf",
                                    lab, g)),
         pl, width = 5, height = 4.5)
}

# =====================================================
# Master figure (clean): all panels
# =====================================================
row_volc <- plot_grid(plotlist = panels_volc, ncol = 4,
                      labels = c("A","B","C","D"), label_size = 13)
row_e_g_h <- plot_grid(pE, pG, pH, ncol = 3,
                       labels = c("E","G","H"), label_size = 13,
                       rel_widths = c(1, 0.8, 1.6))
row_enrich <- plot_grid(plotlist = enrich_panels, ncol = 4,
                        labels = c("F1","F2","F3","F4"), label_size = 13)
row_rank <- plot_grid(plotlist = rank_panels, ncol = 4,
                      labels = c("I1","I2","I3","I4"), label_size = 13)

title_g <- ggdraw() +
  draw_label("Block29  Virtual perturbation of VEGFA/LAMB1/RAC1/PLOD1 (scTenifoldKnk + Geneformer)",
             fontface = "bold", size = 13) +
  draw_label("scTenifoldKnk: BH FDR not significant (exploratory). Geneformer: zero-expression virtual KD.",
             y = 0.3, size = 9, colour = "grey30")

master <- plot_grid(title_g, row_volc, row_e_g_h, row_enrich, row_rank,
                    ncol = 1, rel_heights = c(0.08, 1, 1.2, 1.4, 1.1))

ggsave(file.path(FIG_DIR, "Block29_master_clean.png"), master,
       width = 20, height = 22, dpi = 600, bg = "white", limitsize = FALSE)
ggsave(file.path(FIG_DIR, "Block29_master_clean.pdf"), master,
       width = 20, height = 22, limitsize = FALSE)

cat("Block29 replot done. Outputs in:", FIG_DIR, "\n")
