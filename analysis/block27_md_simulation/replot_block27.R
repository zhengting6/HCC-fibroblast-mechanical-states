#!/usr/bin/env Rscript
# replot_block27.R
# Re-generates Block27 (all-atom MD) master + individual panels
# from pre-computed TSV time-series and RMSF tables. Does NOT rerun MD.
# Trajectory DCD lives on /hy-tmp on the GPU host and is not required for replotting.

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(data.table)
  library(grid)
  library(gridExtra)
  library(scales)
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

BLOCK_DIR <- file.path(PROJECT_ROOT, "results", "block27_md_simulation")
DATA_DIR  <- file.path(BLOCK_DIR, "data")
FIG_DIR   <- file.path(BLOCK_DIR, "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- Load tables (prefer full production; fall back gracefully) ----
ts_path   <- file.path(DATA_DIR, "block27_md_metrics_timeseries.tsv")
rmsf_path <- file.path(DATA_DIR, "block27_residue_rmsf_contacts.tsv")
sum_path  <- file.path(DATA_DIR, "block27_full_analysis_summary.tsv")
pair_path <- file.path(DATA_DIR, "block27_selected_pair.tsv")

ts   <- fread(ts_path)
rmsf <- fread(rmsf_path)
fsum <- fread(sum_path)
pair <- fread(pair_path)

drug <- pair$drug[1]; gene <- pair$gene[1]
be   <- pair$binding_energy_kcal_mol[1]
prod_ns <- as.numeric(fsum[metric == "time_end_ns", value][1])

theme_pub <- theme_cowplot(11) +
  theme(plot.title = element_text(size = 12, face = "bold"),
        axis.title = element_text(size = 11))

smooth_line <- function(p, span = 0.08) {
  p + geom_smooth(method = "loess", span = span, se = FALSE,
                  colour = "red", linewidth = 0.6)
}

# =====================================================
# Panel A: Protein CA RMSD time series
# =====================================================
pA <- ggplot(ts, aes(x = time_ns, y = protein_CA_RMSD_A)) +
  geom_line(colour = "steelblue", linewidth = 0.4, alpha = 0.85) +
  labs(title = "Protein CA RMSD",
       x = "Time (ns)", y = expression(RMSD~"("*ring(A)*")")) +
  theme_pub
pA <- smooth_line(pA)
ggsave(file.path(FIG_DIR, "Block27_panel_A_protein_RMSD.png"), pA,
       width = 6, height = 4, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block27_panel_A_protein_RMSD.pdf"), pA,
       width = 6, height = 4)

# =====================================================
# Panel B: Ligand RMSD time series
# =====================================================
pB <- ggplot(ts, aes(x = time_ns, y = ligand_RMSD_A)) +
  geom_line(colour = "darkorange", linewidth = 0.4, alpha = 0.85) +
  labs(title = sprintf("Ligand RMSD (%s)", drug),
       x = "Time (ns)", y = expression(RMSD~"("*ring(A)*")")) +
  theme_pub
pB <- smooth_line(pB)
ggsave(file.path(FIG_DIR, "Block27_panel_B_ligand_RMSD.png"), pB,
       width = 6, height = 4, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block27_panel_B_ligand_RMSD.pdf"), pB,
       width = 6, height = 4)

# =====================================================
# Panel C: Radius of gyration
# =====================================================
pC <- ggplot(ts, aes(x = time_ns, y = Rg_A)) +
  geom_line(colour = "darkgreen", linewidth = 0.4, alpha = 0.85) +
  labs(title = "Protein radius of gyration",
       x = "Time (ns)", y = expression(R[g]~"("*ring(A)*")")) +
  theme_pub
pC <- smooth_line(pC)
ggsave(file.path(FIG_DIR, "Block27_panel_C_Rg.png"), pC,
       width = 6, height = 4, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block27_panel_C_Rg.pdf"), pC,
       width = 6, height = 4)

# =====================================================
# Panel D: H-bond count (protein - ligand)
# =====================================================
pD <- ggplot(ts, aes(x = time_ns, y = hbond_count)) +
  geom_line(colour = "grey50", linewidth = 0.3, alpha = 0.6) +
  geom_smooth(method = "loess", span = 0.08, se = FALSE,
              colour = "purple", linewidth = 0.7) +
  scale_y_continuous(breaks = pretty_breaks()) +
  labs(title = "Protein-ligand H-bond count",
       x = "Time (ns)", y = "Number of H-bonds") +
  theme_pub
ggsave(file.path(FIG_DIR, "Block27_panel_D_hbonds.png"), pD,
       width = 6, height = 4, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block27_panel_D_hbonds.pdf"), pD,
       width = 6, height = 4)

# =====================================================
# Panel E: Per-residue RMSF
# =====================================================
top_rmsf <- rmsf[order(-RMSF_A)][1:5]
pE <- ggplot(rmsf, aes(x = residue_seq, y = RMSF_A)) +
  geom_line(colour = "firebrick", linewidth = 0.45) +
  geom_point(data = top_rmsf, aes(x = residue_seq, y = RMSF_A),
             colour = "black", size = 1.6) +
  ggrepel::geom_text_repel(data = top_rmsf,
                           aes(label = residue_label),
                           size = 3, max.overlaps = 20) +
  labs(title = "Per-residue RMSF (top 5 mobile residues labelled)",
       x = "Residue index", y = expression(RMSF~"("*ring(A)*")")) +
  theme_pub
ggsave(file.path(FIG_DIR, "Block27_panel_E_RMSF.png"), pE,
       width = 7, height = 4, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block27_panel_E_RMSF.pdf"), pE,
       width = 7, height = 4)

# =====================================================
# Panel F: Production-run summary table
# =====================================================
key_rows <- c("mode","n_frames","time_end_ns","n_atoms","n_protein_atoms",
              "n_ligand_atoms","protein_CA_RMSD_final_A","ligand_RMSD_final_A",
              "Rg_final_A","hbond_count_final")
fsum_tab <- fsum[metric %in% key_rows]
fsum_tab[, value := ifelse(grepl("\\.", value) & !grepl("[A-Za-z]", value),
                           sprintf("%.3f", as.numeric(value)),
                           as.character(value))]
fsum_tab <- rbind(data.table(metric = "drug-gene pair",
                             value = sprintf("%s | %s", drug, gene)),
                  data.table(metric = "Vina binding energy (kcal/mol)",
                             value = sprintf("%.3f", be)),
                  fsum_tab)
setnames(fsum_tab, c("Metric", "Value"))

tbl_theme <- ttheme_default(
  core    = list(fg_params = list(cex = 0.78)),
  colhead = list(fg_params = list(cex = 0.82, fontface = "bold"),
                 bg_params = list(fill = "grey85"))
)
tg <- tableGrob(fsum_tab, rows = NULL, theme = tbl_theme)
pF_grob <- arrangeGrob(
  textGrob(sprintf("Production-run summary (%.0f ns)", prod_ns),
           gp = gpar(fontsize = 12, fontface = "bold")),
  tg, ncol = 1, heights = unit.c(unit(1.2, "lines"), unit(1, "null")))

ggsave(file.path(FIG_DIR, "Block27_panel_F_summary.png"), pF_grob,
       width = 6, height = 4.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block27_panel_F_summary.pdf"), pF_grob,
       width = 6, height = 4.5)
pF <- ggdraw() + draw_grob(pF_grob)

# =====================================================
# Master: all 6 panels (A-F)
# =====================================================
row1 <- plot_grid(pA, pB, pC, ncol = 3, labels = c("A","B","C"), label_size = 14)
row2 <- plot_grid(pD, pE, pF, ncol = 3, labels = c("D","E","F"), label_size = 14,
                  rel_widths = c(1, 1.1, 1))

title_g <- ggdraw() +
  draw_label(sprintf("Block27  All-atom MD: %s - %s, %.0f ns OpenMM/ff14SB+GAFF2, TIP3P, NPT 300 K",
                     drug, gene, prod_ns),
             fontface = "bold", size = 13) +
  draw_label(sprintf("Block26 Vina docking energy: %.2f kcal/mol", be),
             y = 0.3, size = 9, colour = "grey30")

master_full <- plot_grid(title_g,
                         plot_grid(row1, row2, ncol = 1),
                         ncol = 1, rel_heights = c(0.08, 1))

ggsave(file.path(FIG_DIR, "Block27_master_clean.png"), master_full,
       width = 16, height = 9.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block27_master_clean.pdf"), master_full,
       width = 16, height = 9.5)

cat("Block27 replot done. Outputs in:", FIG_DIR, "\n")
