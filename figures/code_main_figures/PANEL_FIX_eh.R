#!/usr/bin/env Rscript
# Panels e and h redrawn from the data with one shared indigo scale.
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(readr); library(ggrastr)
})
root <- Sys.getenv("LIHC_ROOT", ".")
proj <- file.path(root, "figures")
source(file.path(proj, "code_main_figures/style.R"))
out <- Sys.getenv("NC_MAIN_PANEL_OUT", file.path(proj, "main_figures/enrichment_panels"))
one <- function(p) { z <- Sys.glob(file.path(root, p)); if (!length(z)) stop("missing ", p); z[[1]] }

# One ramp for both panels. Two things were wrong with the pair it replaces: e and
# h carried the SAME score in two different hues (plum and rose), and every ramp in
# Figure 1 ran from white to a mid-saturation tone, so the whole figure had no dark
# values and read as one wash. This runs to a genuinely dark end and gives the
# GWAS trait-relevance score one identity, distinct from the red that b, d, j, k and
# o spend on mechanical activity and abundance. Indigo, not violet: the mid tone of a
# violet ramp lands on the T/NK categorical colour (#8E7CC3), and h's rows ARE cell
# types.
TRS_RAMP <- c("#F4F6FB", "#D8DDF0", "#AFB8E0", "#7F8CC6", "#5059A0", "#2A2E63")
TRS_PLUM <- TRS_RAMP
TRS_ROSE <- TRS_RAMP
CT <- c("Fibroblast", "Endothelial", "Hepatocyte", "Myeloid", "B", "T/NK")

cells <- read_tsv(one("results/block02_*/data/block02_scpagwas_cell_scores.tsv.gz"),
                  show_col_types = FALSE)
site <- read_tsv(one("results/block02_*/data/block02_scpagwas_site_celltype_summary.tsv"),
                 show_col_types = FALSE)

# one scale for both panels, clipped at the 1st and 99th percentile of the cells so
# a handful of extreme cells cannot flatten the rest of the map
lim <- as.numeric(quantile(cells$scPagwas_TRS, c(0.01, 0.99), na.rm = TRUE))
lim <- c(floor(lim[1] * 20) / 20, ceiling(max(lim[2], max(site$trs_mean)) * 20) / 20)

lab <- cells %>% filter(celltype %in% CT) %>% group_by(celltype) %>%
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")

p_e <- ggplot(cells, aes(UMAP_1, UMAP_2, colour = scPagwas_TRS)) +
  geom_point(size = 0.12, stroke = 0) +
  geom_text(data = lab, aes(UMAP_1, UMAP_2, label = celltype), colour = "#1A1A1A",
            size = 1.9, fontface = "bold", inherit.aes = FALSE) +
  scale_colour_gradientn(colours = TRS_PLUM, limits = lim, oob = scales::squish,
                         name = "TRS",
                         guide = guide_colourbar(title.position = "top",
                                                 display = "rectangles")) +
  labs(x = "UMAP1", y = "UMAP2", title = "scPagwas trait relevance") +
  theme_nc(6.4) +
  theme(plot.title = element_text(face = "bold", hjust = 0, size = 7),
        axis.text = element_blank(), axis.ticks = element_blank(),
        legend.key.width = unit(2.4, "mm"), legend.key.height = unit(7, "mm"),
        legend.title = element_text(size = 5.4, hjust = 0), legend.text = element_text(size = 5),
        plot.margin = margin(2, 2, 2, 2))

# h: the same score by anatomical site, rows ordered as the UMAP reads
SITE <- c("Lymph", "Normal", "PVTT", "Tumor")
hd <- site %>% filter(celltype %in% CT) %>%
  mutate(site = factor(site, SITE),
         celltype = factor(celltype, rev(c("Hepatocyte", "Myeloid", "Fibroblast",
                                           "Endothelial", "B", "T/NK"))))
p_h <- ggplot(hd, aes(site, celltype, fill = trs_mean)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", trs_mean),
                colour = trs_mean > lim[1] + 0.62 * diff(lim)), size = 1.75) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "#2B2B2B"), guide = "none") +
  scale_fill_gradientn(colours = TRS_ROSE, limits = lim, oob = scales::squish,
                       name = "TRS",
                       guide = guide_colorbar(title.position = "top",
                                              display = "rectangles")) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "Trait relevance by site") +
  theme_nc(6.4) +
  theme(plot.title = element_text(face = "bold", hjust = 0, size = 7),
        axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text = element_text(size = 5.6),
        legend.key.width = unit(2.4, "mm"), legend.key.height = unit(7, "mm"),
        legend.title = element_text(size = 5.4, hjust = 0), legend.text = element_text(size = 5),
        plot.margin = margin(2, 2, 2, 2))

save_pub_r(p_e, file.path(out, "Figure1e_TRS_umap_blue"), 56, 44)
save_pub_r(p_h, file.path(out, "Figure1h_TRS_site_blue"), 56, 44)
cat("shared scale:", sprintf("%.2f to %.2f", lim[1], lim[2]), "\n")
print(as.data.frame(hd %>% select(site, celltype, trs_mean)), digits = 3)
