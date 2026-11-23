#!/usr/bin/env Rscript
# Block25 replot: GraphBAN drug-gene interaction visualisations.
# IMPORTANT: No pair passed the prespecified cutoff (Score > 0.7).
# Figures are explicitly labelled as exploratory top-ranked, NOT confirmed key interactions.
#
# Panels:
#   A: GraphBAN score distribution across all 572 candidate pairs (with 0.7 cutoff line)
#   B: Top-10 candidate pairs bar (ranked GraphBAN score)
#   C: Top-10 candidate pairs network (drug-gene bipartite)
#   D: Top-10 candidate pairs dotplot (drug x gene, dot = score, size = -log10 p_value_block24)

suppressPackageStartupMessages({
  library(ggplot2); library(cowplot); library(data.table)
  library(tidyr); library(dplyr); library(igraph); library(ggraph); library(patchwork); library(ggrepel)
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

BLOCK_DIR <- file.path(PROJECT_ROOT, "results", "block25_drug_gene_network")
DATA_DIR  <- file.path(BLOCK_DIR, "data")
FIG_DIR   <- file.path(BLOCK_DIR, "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

all_pairs <- fread(file.path(DATA_DIR, "block25_graphban_all_pairs_with_score.tsv"))
top10     <- fread(file.path(DATA_DIR, "block25_graphban_top10_pairs.tsv"))

CUTOFF <- 0.7
n_pass <- sum(all_pairs$GraphBAN_score > CUTOFF, na.rm = TRUE)
exploratory_note <- "Exploratory ranking — no pair passed the prespecified Score > 0.7 cutoff"

# Clean drug label
clean_drug <- function(x) sub("_\\d+$", "", x)
top10[, drug_label := clean_drug(drug_base)]

gene_colors <- c(VEGFA = "#E63946", LAMB1 = "#2E86AB", RAC1 = "#F59E0B", PLOD1 = "#10B981")

# =========================================================
# Panel A: Score distribution of all 572 pairs
# =========================================================
make_panelA <- function() {
  ggplot(all_pairs, aes(x = GraphBAN_score)) +
    geom_histogram(binwidth = 0.02, fill = "#5C7CFA", color = "white", alpha = 0.9) +
    geom_vline(xintercept = CUTOFF, color = "#E63946", linewidth = 1, linetype = "dashed") +
    annotate("text", x = CUTOFF + 0.005, y = Inf,
             label = paste0("Prespecified cutoff = ", CUTOFF, "  (n passing = ", n_pass, ")"),
             color = "#E63946", hjust = 0, vjust = 1.4, size = 3.4, fontface = "bold") +
    annotate("text", x = max(all_pairs$GraphBAN_score, na.rm = TRUE),
             y = Inf, label = paste0("max = ", round(max(all_pairs$GraphBAN_score, na.rm = TRUE), 3)),
             hjust = 1.05, vjust = 3.0, size = 3) +
    labs(x = "GraphBAN binding affinity score",
         y = paste0("# drug-gene pairs (n=", nrow(all_pairs), ")"),
         title = "GraphBAN score distribution across all candidate pairs",
         subtitle = exploratory_note) +
    theme_cowplot(11) +
    theme(plot.title = element_text(size = 11, face = "bold"),
          plot.subtitle = element_text(size = 9, color = "#E63946", face = "italic"))
}

# =========================================================
# Panel B: top10 ranked bar
# =========================================================
make_panelB <- function() {
  d <- copy(top10)
  d[, pair_label := paste0(drug_label, " | ", gene)]
  d[, pair_label := factor(pair_label, levels = pair_label[order(GraphBAN_score)])]
  ggplot(d, aes(x = pair_label, y = GraphBAN_score, fill = gene)) +
    geom_col(width = 0.7, alpha = 0.9) +
    geom_hline(yintercept = CUTOFF, color = "#E63946", linewidth = 0.8, linetype = "dashed") +
    geom_text(aes(label = sprintf("%.3f", GraphBAN_score)),
              hjust = -0.15, size = 3) +
    coord_flip() +
    scale_fill_manual(values = gene_colors, name = "Prognostic gene") +
    ylim(0, max(d$GraphBAN_score) * 1.15) +
    labs(x = NULL, y = "GraphBAN score",
         title = "Top-10 candidate drug-gene pairs (exploratory ranking)",
         subtitle = exploratory_note) +
    theme_cowplot(11) +
    theme(legend.position = "top",
          axis.text.y = element_text(size = 9),
          plot.title = element_text(size = 11, face = "bold"),
          plot.subtitle = element_text(size = 9, color = "#E63946", face = "italic"))
}

# =========================================================
# Panel C: bipartite network of top10
# =========================================================
make_panelC <- function() {
  edges <- top10[, .(from = drug_label, to = gene, score = GraphBAN_score)]
  nodes <- data.table(
    name = unique(c(edges$from, edges$to))
  )
  nodes[, type := ifelse(name %in% top10$gene, "Gene", "Drug")]
  g <- graph_from_data_frame(edges, vertices = nodes, directed = FALSE)
  set.seed(42)
  ggraph(g, layout = "fr") +
    geom_edge_link(aes(width = score, alpha = score), color = "#94A3B8") +
    geom_node_point(aes(color = type, shape = type), size = 8) +
    geom_node_text(aes(label = name), repel = TRUE, size = 3.2, fontface = "bold") +
    scale_edge_width(range = c(0.5, 2.2), name = "Score") +
    scale_edge_alpha(range = c(0.5, 0.9), guide = "none") +
    scale_color_manual(values = c(Drug = "#F59E0B", Gene = "#5C7CFA"), name = "Node") +
    scale_shape_manual(values = c(Drug = 17, Gene = 19), name = "Node") +
    labs(title = "Top-10 candidate drug-gene network",
         subtitle = exploratory_note) +
    theme_void() +
    theme(plot.title = element_text(size = 11, face = "bold", hjust = 0.02),
          plot.subtitle = element_text(size = 9, color = "#E63946", face = "italic", hjust = 0.02),
          legend.position = "right")
}

# =========================================================
# Panel D: top10 dotplot drug x gene
# =========================================================
make_panelD <- function() {
  d <- copy(top10)
  d[, drug_label := factor(drug_label, levels = unique(drug_label[order(-GraphBAN_score)]))]
  d[, gene := factor(gene, levels = c("VEGFA","LAMB1","RAC1","PLOD1"))]
  d[, neglogp24 := -log10(pmax(p_value_block24, 1e-300))]
  ggplot(d, aes(x = gene, y = drug_label)) +
    geom_point(aes(size = neglogp24, color = GraphBAN_score)) +
    scale_color_gradient2(low = "#2E86AB", mid = "#FDE68A", high = "#E63946",
                          midpoint = 0.55, name = "GraphBAN") +
    scale_size_continuous(range = c(3, 8), name = "-log10(Block24 p)") +
    labs(x = "Prognostic gene", y = "Drug (top-10)",
         title = "Top-10 candidate pair dotplot",
         subtitle = exploratory_note) +
    theme_cowplot(11) +
    theme(plot.title = element_text(size = 11, face = "bold"),
          plot.subtitle = element_text(size = 9, color = "#E63946", face = "italic"),
          axis.text.y = element_text(size = 9))
}

# ---- Build
pA <- make_panelA()
pB <- make_panelB()
pC <- make_panelC()
pD <- make_panelD()

# ---- Individual panels
ggsave(file.path(FIG_DIR, "Block25_panel_A_score_distribution.png"), pA,
       width = 9, height = 5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block25_panel_B_top10_ranked_bar.png"), pB,
       width = 9, height = 6, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block25_panel_C_top10_network.png"), pC,
       width = 9, height = 7, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block25_panel_D_top10_dotplot.png"), pD,
       width = 7.5, height = 6, dpi = 600, bg = "white")

# ---- Master: 2x2
row1 <- plot_grid(pA, pB, ncol = 2, rel_widths = c(1, 1),
                  labels = c("A","B"), label_size = 14)
row2 <- plot_grid(pC, pD, ncol = 2, rel_widths = c(1.2, 1),
                  labels = c("C","D"), label_size = 14)
master <- plot_grid(row1, row2, ncol = 1, rel_heights = c(1, 1.15))

ggsave(file.path(FIG_DIR, "Block25_master_clean.png"),
       master, width = 17, height = 13, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block25_master_clean.pdf"),
       master, width = 17, height = 13, bg = "white")

cat("[Block25] done. NOTE: 0 pairs passed Score>0.7 cutoff; figures shown as exploratory.\n")
