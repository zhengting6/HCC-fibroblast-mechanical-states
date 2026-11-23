#!/usr/bin/env Rscript
# Replot Block20: GSVA pathway activity, high vs low risk.
# Reads precomputed TSVs in data/. Does NOT recompute GSVA scores.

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

block_dir <- file.path(PROJECT_ROOT, "results", "block20_gsva_pathway_activity")
data_dir  <- file.path(block_dir, "data")
fig_dir   <- file.path(block_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

diff_dt   <- fread(file.path(data_dir, "block20_gsva_differential.tsv"))
sel       <- fread(file.path(data_dir, "block20_selected_pathways.tsv"))
gsva_raw  <- fread(file.path(data_dir, "block20_gsva_scores.tsv"))

# risk group assignment for samples (from block15)
risk_path <- file.path(PROJECT_ROOT, "results", "block15_101_machine_learning",
                       "data", "block15_tcga_risk_scores.tsv")
risk_dt <- fread(risk_path)

pretty_id <- function(id, width = 48) {
  s <- gsub("^GOBP_|^GOCC_|^GOMF_|^GO_|^KEGG_|^HALLMARK_|^REACTOME_", "", id)
  s <- gsub("_", " ", s, fixed = TRUE)
  s <- gsub("\\s+", " ", s); s <- trimws(s)
  ifelse(nchar(s) > width, paste0(substr(s, 1, width - 3), "..."), s)
}

theme_clean <- theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 11.5),
        plot.subtitle = element_text(size = 9, color = "grey40"),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

PAL <- c("High risk" = "#d9a441", "Low risk" = "#2fa7a0")

# ---------- A: GO barplot ----------
panel_A <- function() {
  go_src <- unique(diff_dt$source[grepl("GO BP", diff_dt$source)])[1]
  d <- diff_dt[source == go_src]
  high <- head(d[t_value > 0][order(adj.P.Val, -t_value)], 10)
  low  <- head(d[t_value < 0][order(adj.P.Val,  t_value)], 10)
  pl   <- rbind(low, high)
  pl[, label := pretty_id(ID, width = 50)]
  pl[, label := factor(label, levels = label[order(t_value)])]
  ggplot(pl, aes(x = t_value, y = label, fill = direction_by_t)) +
    geom_vline(xintercept = 0, color = "grey60", linewidth = 0.4) +
    geom_col(width = 0.72, color = NA) +
    geom_text(aes(label = sprintf("%.2f", t_value),
                  x = ifelse(t_value > 0, t_value + 0.25, t_value - 0.25),
                  hjust = ifelse(t_value > 0, 0, 1)),
              size = 2.6, color = "black") +
    scale_fill_manual(values = PAL, name = NULL) +
    labs(title = "A. GSVA: MSigDB GO BP",
         subtitle = "Top 10 each direction, limma t (High vs Low risk)",
         x = "Differential GSVA activity (t)", y = NULL) +
    theme_clean +
    theme(legend.position = "top", legend.key.size = unit(8, "pt"))
}

# ---------- B: KEGG barplot ----------
panel_B <- function() {
  kg_src <- unique(diff_dt$source[grepl("KEGG", diff_dt$source)])[1]
  d <- diff_dt[source == kg_src]
  high <- head(d[t_value > 0][order(adj.P.Val, -t_value)], 10)
  low  <- head(d[t_value < 0][order(adj.P.Val,  t_value)], 10)
  pl   <- rbind(low, high)
  pl[, label := pretty_id(ID, width = 50)]
  pl[, label := factor(label, levels = label[order(t_value)])]
  ggplot(pl, aes(x = t_value, y = label, fill = direction_by_t)) +
    geom_vline(xintercept = 0, color = "grey60", linewidth = 0.4) +
    geom_col(width = 0.72, color = NA) +
    geom_text(aes(label = sprintf("%.2f", t_value),
                  x = ifelse(t_value > 0, t_value + 0.15, t_value - 0.15),
                  hjust = ifelse(t_value > 0, 0, 1)),
              size = 2.6, color = "black") +
    scale_fill_manual(values = PAL, name = NULL) +
    labs(title = "B. GSVA: MSigDB KEGG",
         subtitle = "Top 10 each direction, limma t (High vs Low risk)",
         x = "Differential GSVA activity (t)", y = NULL) +
    theme_clean +
    theme(legend.position = "top", legend.key.size = unit(8, "pt"))
}

# ---------- C: heatmap of selected pathways ----------
panel_C <- function() {
  sel_ids <- unique(sel$ID)
  score_mat <- as.matrix(gsva_raw[match(sel_ids, gsva_raw$pathway_id),
                                  -1, with = FALSE])
  rownames(score_mat) <- sel_ids
  storage.mode(score_mat) <- "numeric"

  # align risk scores
  r <- risk_dt[match(colnames(score_mat), risk_dt$sample_id)]
  ord <- order(r$risk_score)
  score_mat <- score_mat[, ord, drop = FALSE]
  r <- r[ord]

  # z-score by row, clip extremes so colour scale is informative
  z <- t(scale(t(score_mat))); z[!is.finite(z)] <- 0
  z[z >  2.5] <-  2.5
  z[z < -2.5] <- -2.5

  row_labels <- pretty_id(rownames(z), width = 46)
  row_labels <- make.unique(row_labels)
  n_path <- length(row_labels)
  n_samp <- ncol(z)

  long <- data.table(
    pathway = rep(row_labels, times = n_samp),
    sample_idx = rep(seq_len(n_samp), each = n_path),
    z = as.vector(z)
  )

  # risk-group annotation as a tile row
  ann <- data.table(pathway = "Risk group",
                    sample_idx = seq_len(n_samp),
                    z = ifelse(r$risk_group == "High", 2.5, -2.5))
  plot_df <- rbind(long, ann)
  plot_df[, pathway := factor(pathway,
                              levels = c(rev(row_labels), "Risk group"))]

  ggplot(plot_df, aes(x = sample_idx, y = pathway, fill = z)) +
    geom_tile() +
    scale_fill_gradient2(low = "#2fa7a0", mid = "white", high = "#d9a441",
                         midpoint = 0, limits = c(-2.5, 2.5), name = "Z-score") +
    labs(title = "C. Sample-level GSVA landscape across TCGA-LIHC",
         subtitle = "Samples ordered by risk score (low to high); top row marks risk group",
         x = "TCGA-LIHC tumors ordered by risk score", y = NULL) +
    theme_clean +
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.text.y = element_text(size = 8),
          legend.position = "right",
          legend.key.size = unit(8, "pt"))
}

pA <- panel_A(); pB <- panel_B(); pC <- panel_C()

save_panel <- function(plt, name, w, h) {
  ggsave(file.path(fig_dir, paste0("Block20_panel_", name, ".png")),
         plt, width = w, height = h, dpi = 600, bg = "white")
  ggsave(file.path(fig_dir, paste0("Block20_panel_", name, ".pdf")),
         plt, width = w, height = h, bg = "white")
  message("  wrote Block20_panel_", name, ".png/pdf")
}
save_panel(pA, "A_GO_barplot",   9.0, 6.0)
save_panel(pB, "B_KEGG_barplot", 9.0, 6.0)
save_panel(pC, "C_GSVA_heatmap", 13.0, 7.0)

# ---------- Master ----------
top    <- plot_grid(pA, pB, ncol = 2, rel_widths = c(1, 1))
master <- plot_grid(top, pC, ncol = 1, rel_heights = c(1, 1.05))
master <- ggdraw() +
  draw_label("Block 20 - GSVA pathway activity, high vs low risk",
             fontface = "bold", size = 14, x = 0.5, y = 0.99) +
  draw_plot(master, y = 0, height = 0.97)

ggsave(file.path(fig_dir, "Block20_master_clean.png"),
       master, width = 18, height = 14, dpi = 600, bg = "white")
ggsave(file.path(fig_dir, "Block20_master_clean.pdf"),
       master, width = 18, height = 14, bg = "white")
message("wrote Block20_master_clean.png/pdf")
message("Done.")
