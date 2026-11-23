#!/usr/bin/env Rscript
# replot_block26.R
# Re-generates Block26 (molecular docking) master + individual panels
# from existing TSV outputs and pre-rendered PyMOL PNGs. Does NOT rerun docking.

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(data.table)
  library(viridis)
  library(grid)
  library(png)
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

BLOCK_DIR <- file.path(PROJECT_ROOT, "results", "block26_molecular_docking")
DATA_DIR  <- file.path(BLOCK_DIR, "data")
FIG_DIR   <- file.path(BLOCK_DIR, "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

mat  <- fread(file.path(DATA_DIR, "block26_drug_gene_matrix_docking_results.tsv"))
plip <- tryCatch(
  fread(file.path(DATA_DIR, "block26_best_pair_plip_style_interactions.tsv")),
  error = function(e) NULL)

theme_pub <- theme_cowplot(11) +
  theme(plot.title = element_text(size = 12, face = "bold"))

# =====================================================
# Panel A: 3x4 (drug x gene) binding-energy heatmap
# =====================================================
genes_order <- c("VEGFA", "LAMB1", "RAC1", "PLOD1")
drugs_order <- c("Staurosporine", "Pictilisib", "Navitoclax")
mat[, drug := factor(drug, levels = drugs_order)]
mat[, gene := factor(gene, levels = genes_order)]

best <- mat[which.min(binding_energy_kcal_mol)]
pA <- ggplot(mat, aes(x = gene, y = drug, fill = binding_energy_kcal_mol)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f", binding_energy_kcal_mol)),
            size = 4, colour = "black") +
  geom_tile(data = best, fill = NA, colour = "red", linewidth = 1.5) +
  scale_fill_viridis_c(option = "B", direction = -1,
                       name = "Binding\nenergy\n(kcal/mol)") +
  labs(title = "Drug x prognostic-gene binding-energy matrix (AutoDock Vina)",
       x = "Final prognostic gene", y = "Block25 candidate drug") +
  theme_pub +
  theme(panel.grid = element_blank(), axis.ticks = element_blank())

ggsave(file.path(FIG_DIR, "Block26_panel_A_matrix_heatmap.png"), pA,
       width = 7, height = 4.2, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block26_panel_A_matrix_heatmap.pdf"), pA,
       width = 7, height = 4.2)

# =====================================================
# Panel B: ranked bars
# =====================================================
mat[, pair := paste0(drug, " - ", gene)]
mat_sorted <- mat[order(binding_energy_kcal_mol)]
mat_sorted[, pair := factor(pair, levels = pair)]

pB <- ggplot(mat_sorted,
             aes(x = pair, y = binding_energy_kcal_mol,
                 fill = binding_energy_kcal_mol)) +
  geom_col(width = 0.75) +
  geom_text(aes(label = sprintf("%.2f", binding_energy_kcal_mol)),
            hjust = -0.1, size = 3.2) +
  coord_flip() +
  scale_fill_viridis_c(option = "B", direction = -1, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(title = "Ranked Vina binding energies (12 pairs)",
       x = NULL, y = "Binding energy (kcal/mol; more negative = stronger)") +
  theme_pub

ggsave(file.path(FIG_DIR, "Block26_panel_B_ranked_bars.png"), pB,
       width = 7, height = 5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block26_panel_B_ranked_bars.pdf"), pB,
       width = 7, height = 5)

# =====================================================
# Panels C, D, E: read pre-rendered PyMOL PNGs
# =====================================================
read_png_grob <- function(p) {
  if (!file.exists(p)) return(NULL)
  img <- readPNG(p)
  rasterGrob(img, interpolate = TRUE)
}

# Use existing pre-rendered PyMOL PNGs (kept in figures/)
overall_png <- file.path(FIG_DIR, "Block26_panel_C_overall_highres.png")
site_png    <- file.path(FIG_DIR, "Block26_panel_D_binding_site_highres.png")
plip_png    <- file.path(FIG_DIR, "Block26_panel_E_plip_interaction_map.png")

g_overall <- read_png_grob(overall_png)
g_site    <- read_png_grob(site_png)
g_plip    <- read_png_grob(plip_png)

pC <- if (!is.null(g_overall)) {
  ggdraw() + draw_grob(g_overall) +
    draw_label(sprintf("Top complex: %s - %s (%.2f kcal/mol)",
                       best$drug, best$gene, best$binding_energy_kcal_mol),
               x = 0.5, y = 0.97, size = 11, fontface = "bold")
} else ggdraw() + draw_label("PyMOL overall PNG missing", size = 11)

pD <- if (!is.null(g_site)) {
  ggdraw() + draw_grob(g_site) +
    draw_label("Binding-site close-up", x = 0.5, y = 0.97,
               size = 11, fontface = "bold")
} else ggdraw() + draw_label("PyMOL site PNG missing", size = 11)

pE <- if (!is.null(g_plip)) {
  ggdraw() + draw_grob(g_plip) +
    draw_label("PLIP-style interaction map", x = 0.5, y = 0.97,
               size = 11, fontface = "bold")
} else ggdraw() + draw_label("PLIP PNG missing", size = 11)

# =====================================================
# Master figure: A + B on row 1; C + D + E on row 2
# =====================================================
row1 <- plot_grid(pA, pB, ncol = 2, labels = c("A", "B"),
                  label_size = 14, rel_widths = c(1, 1))
row2 <- plot_grid(pC, pD, pE, ncol = 3, labels = c("C", "D", "E"),
                  label_size = 14)

title_g <- ggdraw() +
  draw_label("Block26  AutoDock Vina docking of Block25 candidates vs Block15 prognostic genes",
             fontface = "bold", size = 13) +
  draw_label(sprintf("Best pair: %s - %s at %.2f kcal/mol (red box in matrix)",
                     best$drug, best$gene, best$binding_energy_kcal_mol),
             y = 0.3, size = 9, colour = "grey30")

master <- plot_grid(title_g,
                    plot_grid(row1, row2, ncol = 1, rel_heights = c(1, 1.1)),
                    ncol = 1, rel_heights = c(0.07, 1))

ggsave(file.path(FIG_DIR, "Block26_master_clean.png"), master,
       width = 16, height = 11, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block26_master_clean.pdf"), master,
       width = 16, height = 11)

cat("Block26 replot done.\n")
