#!/usr/bin/env Rscript
# Replot Block19: GSEA results for risk groups and single feature genes.
# Reads precomputed TSVs in data/. Does NOT recompute any GSEA.
# Fixes the original URL-in-pathway-name bug by using the ID column
# (e.g. KEGG_SPLICEOSOME) when Description is a URL.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(data.table)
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
    parent <- dirname(d); if (parent == d) break; d <- parent
  }
  stop("Cannot find project root")
}
PROJECT_ROOT <- find_project_root()
setwd(PROJECT_ROOT)

block_dir <- file.path(PROJECT_ROOT, "results", "block19_gene_and_risk_gsea")
data_dir  <- file.path(block_dir, "data")
fig_dir   <- file.path(block_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

GENES <- c("VEGFA", "LAMB1", "RAC1", "PLOD1")

pretty_term <- function(id, desc = NULL, width = 50) {
  # Prefer descriptive Description; fall back to ID when Description is a URL
  # or empty. Strip MSigDB URL prefix and GOBP_/KEGG_ tags. Truncate.
  use <- ifelse(is.na(desc) | desc == "" | grepl("^https?://", desc), id, desc)
  use <- gsub("^https?://www\\.gsea-msigdb\\.org/gsea/msigdb/human/geneset/", "", use)
  use <- gsub("^GOBP_|^GOCC_|^GOMF_|^GO_|^KEGG_|^HALLMARK_|^REACTOME_", "", use)
  use <- gsub("_", " ", use, fixed = TRUE)
  use <- gsub("\\s+", " ", use)
  use <- trimws(use)
  ifelse(nchar(use) > width, paste0(substr(use, 1, width - 3), "..."), use)
}

pick_top <- function(dt, direction = c("positive", "negative"), n = 8) {
  direction <- match.arg(direction)
  d <- dt[is.finite(NES)]
  if (direction == "positive") d <- d[NES > 0][order(p.adjust, -NES)]
  else                          d <- d[NES < 0][order(p.adjust,  NES)]
  head(d, n)
}

theme_clean <- theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 9, color = "grey40"),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

make_dotplot <- function(top_dt, title, subtitle, fill_low, fill_high) {
  if (nrow(top_dt) == 0) {
    return(ggplot() + annotate("text", x = 0.5, y = 0.5,
                               label = "No enrichment terms available",
                               size = 4, color = "grey40") +
             theme_void() + labs(title = title))
  }
  d <- copy(top_dt)
  d[, label := pretty_term(ID, Description, width = 52)]
  d[, label := make.unique(as.character(label))]
  d[, label := factor(label, levels = label[order(NES)])]
  d[, neglog := -log10(pmax(p.adjust, 1e-300))]
  ggplot(d, aes(x = NES, y = label, color = neglog, size = setSize)) +
    geom_segment(aes(x = 0, xend = NES, yend = label),
                 color = "grey75", linewidth = 0.4) +
    geom_point() +
    scale_color_gradient(low = fill_low, high = fill_high,
                         name = expression(-log[10]~FDR)) +
    scale_size_continuous(range = c(2.5, 6), name = "Set size") +
    labs(title = title, subtitle = subtitle,
         x = "Normalised enrichment score (NES)", y = NULL) +
    theme_clean +
    theme(legend.position = "right",
          legend.key.size = unit(8, "pt"))
}

# ---------- Single-gene panels ----------
single_gene_panel <- function(gene) {
  go_path   <- file.path(data_dir, sprintf("block19_single_gene_%s_gsea_go.tsv",   gene))
  kegg_path <- file.path(data_dir, sprintf("block19_single_gene_%s_gsea_kegg.tsv", gene))
  go <- if (file.exists(go_path) && file.size(go_path) > 50) fread(go_path) else data.table()
  kg <- if (file.exists(kegg_path) && file.size(kegg_path) > 50) fread(kegg_path) else data.table()

  # Combine GO + KEGG, tag source, take top positive NES (genes correlated with this gene)
  if (nrow(go) > 0)  go[, db := "GO BP"]
  if (nrow(kg) > 0)  kg[, db := "KEGG"]
  comb <- rbind(go, kg, fill = TRUE)
  top  <- pick_top(comb, "positive", n = 10)
  if (nrow(top) == 0) top <- pick_top(comb, "negative", n = 10)
  if (nrow(top) > 0) {
    top[, label := pretty_term(ID, Description, width = 55)]
    top[, label := make.unique(as.character(label))]
    top[, label := factor(label, levels = label[order(NES)])]
    top[, neglog := -log10(pmax(p.adjust, 1e-300))]
  }
  ggplot(top, aes(x = NES, y = label, color = neglog, size = setSize, shape = db)) +
    geom_segment(aes(x = 0, xend = NES, yend = label),
                 color = "grey75", linewidth = 0.4) +
    geom_point() +
    scale_color_gradient(low = "#fdd49e", high = "#b30000",
                         name = expression(-log[10]~FDR)) +
    scale_size_continuous(range = c(2.5, 6), name = "Set size") +
    scale_shape_manual(values = c("GO BP" = 16, "KEGG" = 17), name = "Database") +
    labs(title = sprintf("%s - single-gene GSEA (top by FDR)", gene),
         subtitle = "Pathways enriched in the gene-correlation ranking",
         x = "Normalised enrichment score (NES)", y = NULL) +
    theme_clean +
    theme(legend.position = "right",
          legend.key.size = unit(8, "pt"))
}

# ---------- Risk-group GSEA panels ----------
risk_go   <- fread(file.path(data_dir, "block19_risk_group_gsea_go.tsv"))
risk_kegg <- fread(file.path(data_dir, "block19_risk_group_gsea_kegg.tsv"))

p_go_high   <- make_dotplot(pick_top(risk_go,   "positive", 10),
                            "GO BP enriched in HIGH-risk tumors",
                            "Positive NES (High vs Low limma t-rank)",
                            "#fdd49e", "#b30000")
p_go_low    <- make_dotplot(pick_top(risk_go,   "negative", 10),
                            "GO BP enriched in LOW-risk tumors",
                            "Negative NES (High vs Low limma t-rank)",
                            "#c6dbef", "#08306b")
p_kegg_high <- make_dotplot(pick_top(risk_kegg, "positive", 10),
                            "KEGG enriched in HIGH-risk tumors",
                            "Positive NES (High vs Low limma t-rank)",
                            "#fdd49e", "#b30000")
p_kegg_low  <- make_dotplot(pick_top(risk_kegg, "negative", 10),
                            "KEGG enriched in LOW-risk tumors",
                            "Negative NES (High vs Low limma t-rank)",
                            "#c6dbef", "#08306b")

panels <- list()
for (g in GENES) panels[[g]] <- single_gene_panel(g)

# ---------- Save individuals ----------
save_panel <- function(plt, name, w = 8, h = 5) {
  ggsave(file.path(fig_dir, paste0("Block19_panel_", name, ".png")),
         plt, width = w, height = h, dpi = 600, bg = "white")
  ggsave(file.path(fig_dir, paste0("Block19_panel_", name, ".pdf")),
         plt, width = w, height = h, bg = "white")
  message("  wrote Block19_panel_", name, ".png/pdf")
}

# Single-gene panels = A,B,C,D
for (i in seq_along(GENES)) {
  letter <- LETTERS[i]
  save_panel(panels[[GENES[i]]], sprintf("%s_single_gene_%s", letter, GENES[i]),
             w = 9, h = 5.2)
}
save_panel(p_go_high,   "E_GO_high_risk",   w = 9, h = 5.2)
save_panel(p_go_low,    "F_GO_low_risk",    w = 9, h = 5.2)
save_panel(p_kegg_high, "G_KEGG_high_risk", w = 9, h = 5.2)
save_panel(p_kegg_low,  "H_KEGG_low_risk",  w = 9, h = 5.2)

# ---------- Master figure ----------
row_genes_top <- plot_grid(panels[[GENES[1]]], panels[[GENES[2]]],
                           ncol = 2, labels = c("A", "B"), label_size = 12)
row_genes_bot <- plot_grid(panels[[GENES[3]]], panels[[GENES[4]]],
                           ncol = 2, labels = c("C", "D"), label_size = 12)
row_risk_go   <- plot_grid(p_go_high, p_go_low,
                           ncol = 2, labels = c("E", "F"), label_size = 12)
row_risk_kegg <- plot_grid(p_kegg_high, p_kegg_low,
                           ncol = 2, labels = c("G", "H"), label_size = 12)

master <- plot_grid(row_genes_top, row_genes_bot, row_risk_go, row_risk_kegg,
                    ncol = 1, rel_heights = c(1, 1, 1, 1))
master <- ggdraw() +
  draw_label("Block 19 - Single-gene & risk-group GSEA (GO BP / KEGG)",
             fontface = "bold", size = 14, x = 0.5, y = 0.995) +
  draw_plot(master, y = 0, height = 0.98)

ggsave(file.path(fig_dir, "Block19_master_clean.png"),
       master, width = 18, height = 22, dpi = 600, bg = "white", limitsize = FALSE)
ggsave(file.path(fig_dir, "Block19_master_clean.pdf"),
       master, width = 18, height = 22, bg = "white", limitsize = FALSE)
message("wrote Block19_master_clean.png/pdf")
message("Done.")
