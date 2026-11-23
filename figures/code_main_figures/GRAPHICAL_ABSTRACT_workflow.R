#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(scales)
})

root <- Sys.getenv("LIHC_ROOT", ".")
proj <- file.path(root, "figures")
source(file.path(proj, "code_main_figures/style.R"))
out <- file.path(proj, "main_figures/enrichment_panels/Figure_full_study_workflow")
benchmark <- Sys.glob(file.path(root, "results/block15_101_machine_learning/data/block15_model_benchmark.tsv"))[[1]]

bm <- read_tsv(benchmark, show_col_types = FALSE) |>
  mutate(evaluable = is.finite(mean_cindex),
         selected = evaluable & mean_cindex == max(mean_cindex, na.rm = TRUE)) |>
  arrange(desc(evaluable), desc(mean_cindex), family, label) |>
  mutate(row = row_number())
stopifnot(nrow(bm) == 101L, sum(bm$evaluable) == 89L)

ink <- "#242424"; muted <- "#68636B"
plum <- "#76517A"; plum_dark <- "#4E3055"; plum_light <- "#E9DCEB"
coral <- "#C65358"; coral_light <- "#F4DEDD"
teal <- "#3A8F8B"; teal_light <- "#D9ECE9"
gold <- "#D7A746"; gold_light <- "#F7EED8"
grey <- "#B6B2B7"

person <- function(x, y, col, s = 1) {
  list(
    annotate("point", x = x, y = y + 2*s, shape = 21, size = 2.2*s,
             stroke = 0.4, fill = col, colour = col),
    annotate("segment", x = x, xend = x, y = y + 1.4*s, yend = y - 0.1*s,
             linewidth = 1.7*s, colour = col, lineend = "round"),
    annotate("segment", x = x - 0.9*s, xend = x + 0.9*s,
             y = y + 0.85*s, yend = y + 0.85*s,
             linewidth = 1.15*s, colour = col, lineend = "round"),
    annotate("segment", x = x, xend = x - 0.7*s,
             y = y, yend = y - 1.4*s, linewidth = 1.1*s,
             colour = col, lineend = "round"),
    annotate("segment", x = x, xend = x + 0.7*s,
             y = y, yend = y - 1.4*s, linewidth = 1.1*s,
             colour = col, lineend = "round")
  )
}

fibroblast <- function(x, y, col, s = 1) {
  d <- data.frame(
    x = x + s*c(-2, -0.9, -0.3, 0.7, 2, 0.8, 0.2, -0.8),
    y = y + s*c(0, 0.7, 1.7, 0.8, 0.1, -0.5, -1.6, -0.7)
  )
  list(
    geom_polygon(data = d, aes(x, y), inherit.aes = FALSE,
                 fill = alpha(col, 0.42), colour = col, linewidth = 0.5),
    annotate("point", x = x, y = y, size = 1.8*s, colour = col)
  )
}

arrow_seg <- function(x, xend, y, yend = y, col = ink, width = 0.6) {
  annotate("segment", x = x, xend = xend, y = y, yend = yend,
           arrow = arrow(length = unit(1.7, "mm"), type = "closed"),
           colour = col, linewidth = width)
}

modules <- tibble::tribble(
  ~xmin, ~xmax, ~ymin, ~ymax, ~fill,
  1.5, 28.5, 42.0, 71.0, "#FCF7F7",
  30.0, 60.0, 42.0, 71.0, "#F7FAF9",
  1.5, 60.0, 3.5, 39.8, "#FBF9FC",
  62.0, 118.5, 3.5, 71.0, "#FCFAF6"
)
headers <- tibble::tribble(
  ~xmin, ~xmax, ~ymin, ~ymax, ~fill,
  1.5, 28.5, 67.4, 71.0, coral_light,
  30.0, 60.0, 67.4, 71.0, teal_light,
  1.5, 60.0, 36.2, 39.8, plum_light,
  62.0, 118.5, 67.4, 71.0, gold_light
)

p <- ggplot() +
  geom_rect(data = modules, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = modules$fill, colour = "#D7D3D8", linewidth = 0.45) +
  geom_rect(data = headers, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = headers$fill, colour = NA) +
  annotate("text", x = 60, y = 76.2,
           label = "Study workflow: fibroblast mechanical states in HCC",
           size = 4.2, fontface = "bold", colour = ink) +
  annotate("text", x = 60, y = 73.2,
           label = "Multi-omic discovery, prognostic modelling and functional validation",
           size = 2.75, colour = muted) +
  annotate("text", x = 3.0, y = 69.2, label = "1  Cohorts and sampling", hjust = 0,
           size = 2.65, fontface = "bold", colour = "#8E3F45") +
  annotate("text", x = 31.2, y = 69.2, label = "2  Single-cell / spatial discovery", hjust = 0,
           size = 2.45, fontface = "bold", colour = "#2B746F") +
  annotate("text", x = 3.0, y = 38.0, label = "3  Prognostic machine-learning screen", hjust = 0,
           size = 2.65, fontface = "bold", colour = plum_dark) +
  annotate("text", x = 64.0, y = 69.2, label = "4-6  Validation, inference and translation", hjust = 0,
           size = 2.45, fontface = "bold", colour = "#8A6823")

# Patient and sample module.
p <- p + person(7, 59.2, coral, 0.95) + person(10, 59.2, coral, 0.95) +
  person(13, 59.2, coral, 0.95)
liver <- data.frame(x = 21.2 + c(-2.4, -1.5, 0.2, 2.2, 2.6, 1.6, 0, -1.3),
                    y = 60.2 + c(0.1, 1.4, 1.7, 1.2, 0.1, -1.1, -1.5, -1.2))
p <- p +
  geom_polygon(data = liver, aes(x, y), inherit.aes = FALSE,
               fill = "#D66A68", colour = ink, linewidth = 0.35) +
  annotate("curve", x = 21.3, xend = 21.4, y = 61.5, yend = 59.0,
           curvature = 0.15, colour = "white", linewidth = 0.6) +
  arrow_seg(14.8, 17.3, 60.0) +
  annotate("text", x = 9.4, y = 54.5, label = "HCC patients", size = 2.2,
           fontface = "bold", colour = ink) +
  annotate("text", x = 21.0, y = 56.0, label = "Paired liver tissues", size = 2.05,
           fontface = "bold", colour = ink) +
  annotate("text", x = 15, y = 51.0, label = "scRNA-seq  |  69,453 cells", size = 2.25,
           fontface = "bold", colour = coral) +
  annotate("text", x = 15, y = 48.3, label = "Spatial transcriptomics  |  12 sections",
           size = 2.05, colour = ink) +
  annotate("text", x = 15, y = 45.8, label = "Bulk survival  |  TCGA-LIHC + GSE14520",
           size = 1.95, colour = ink) +
  annotate("text", x = 15, y = 43.5, label = "HCC GWAS + cis-eQTL resources",
           size = 1.95, colour = muted)

# Discovery module.
set.seed(20261115)
centres <- data.frame(x = c(34.3, 37.4, 40, 35, 41.3, 38.2),
                      y = c(58.8, 61.2, 58.2, 55.5, 54.8, 52.9),
                      col = c("#C65D62", "#D7A746", "#4C9B93", "#8B6AAA", "#6A8FB6", "#B07A9F"))
umap <- bind_rows(lapply(seq_len(nrow(centres)), function(i) {
  data.frame(x = rnorm(42, centres$x[i], 0.55),
             y = rnorm(42, centres$y[i], 0.50), col = centres$col[i])
}))
spots <- expand.grid(x = seq(47.1, 56.1, 0.85), y = seq(52.4, 62.0, 0.78)) |>
  mutate(keep = ((x - 51.6)/4.8)^2 + ((y - 57.2)/5.1)^2 < 1,
         signal = rescale(sin(x*1.8) + cos(y*1.3), c(0, 1))) |>
  filter(keep)
p <- p +
  geom_point(data = umap, aes(x, y, colour = col), size = 0.52,
             alpha = 0.84, show.legend = FALSE) +
  scale_colour_identity() +
  geom_point(data = spots, aes(x, y, fill = signal), shape = 21, size = 1.2,
             stroke = 0.15, colour = "white", show.legend = FALSE) +
  scale_fill_gradientn(colours = c("#EEE7EF", "#D59BBE", "#82507C")) +
  annotate("text", x = 37.8, y = 64.1, label = "Cell atlas", size = 2.5,
           fontface = "bold", colour = ink) +
  annotate("text", x = 37.2, y = 50.5, label = "scPagwas TRS", size = 1.9, colour = muted) +
  annotate("text", x = 51.6, y = 64.1, label = "Spatial mapping", size = 2.5,
           fontface = "bold", colour = ink) +
  annotate("text", x = 52.3, y = 50.5, label = "12-section spatial maps", size = 1.9, colour = muted) +
  annotate("text", x = 45.0, y = 48.6,
           label = "Five mechanical scores nominate 2,182 fibroblasts",
           size = 1.85, colour = ink) +
  fibroblast(35.2, 46.1, "#5D8EB0", 0.72) +
  fibroblast(44.7, 46.1, "#9B7C9E", 0.72) +
  fibroblast(54.2, 46.1, coral, 0.72) +
  arrow_seg(37.8, 41.7, 46.1, col = grey, width = 0.45) +
  arrow_seg(47.3, 51.2, 46.1, col = grey, width = 0.45) +
  annotate("text", x = c(35.2, 44.7, 54.2), y = 43.1,
           label = c("LMS", "MMS", "HMS"), size = 2.3, fontface = "bold",
           colour = c("#4D7795", "#725B75", coral)) +
  annotate("text", x = 45.0, y = 42.0,
           label = "trajectory  |  CellChat  |  metabolism  |  spatial clustering",
           size = 1.55, colour = muted)

# Real 101-configuration heatmap.
family_levels <- unique(bm$family)
family_cols <- setNames(colorRampPalette(c("#5B4568", "#A77BA7", "#D7A746", "#5C9B91", "#C15D61"))
                         (length(family_levels)), family_levels)
heat_fun <- col_numeric(c("#F7F3F7", "#E4CDE4", "#BF8BBB", "#8B557F", "#55304F"),
                        domain = c(0.45, 0.66), na.color = "#E4E1E4")
hm <- bm |>
  transmute(row, family, selected,
            `TCGA CV` = tcga_cv_cindex, GSE14520 = gse14520_cindex, Mean = mean_cindex) |>
  pivot_longer(c(`TCGA CV`, GSE14520, Mean), names_to = "cohort", values_to = "cindex") |>
  mutate(x = recode(cohort, `TCGA CV` = 15.8, GSE14520 = 18.4, Mean = 21.0),
         y = 32.8 - (row - 1)*(23.2/100), fill = heat_fun(cindex))
fam <- bm |>
  mutate(x = 13.55, y = 32.8 - (row - 1)*(23.2/100),
         fill = unname(family_cols[family]))
sel_y <- hm$y[hm$selected][1]
best <- bm |> filter(selected) |> slice(1)
p <- p +
  geom_tile(data = fam, aes(x, y), width = 0.7, height = 0.22,
            fill = fam$fill, colour = NA) +
  geom_tile(data = hm, aes(x, y), width = 2.45, height = 0.22,
            fill = hm$fill, colour = "white", linewidth = 0.06) +
  annotate("rect", xmin = 14.48, xmax = 22.32, ymin = sel_y - 0.18, ymax = sel_y + 0.18,
           fill = NA, colour = coral, linewidth = 0.65) +
  annotate("text", x = c(15.8, 18.4, 21.0), y = 34.1,
           label = c("TCGA", "GSE", "Mean"), size = 1.65,
           fontface = "bold", colour = ink) +
  annotate("text", x = 17.6, y = 7.1,
           label = "All 101 configurations shown  |  grey = not evaluable",
           size = 1.75, colour = muted) +
  annotate("segment", x = 22.5, xend = 25.2, y = sel_y, yend = 29.8,
           arrow = arrow(length = unit(1.4, "mm"), type = "closed"),
           linewidth = 0.45, colour = coral) +
  annotate("text", x = 26, y = 31.8, label = "Selected RSF", hjust = 0,
           size = 2.7, fontface = "bold", colour = coral) +
  annotate("text", x = 26, y = 29.3,
           label = sprintf("Mean C-index %.3f", best$mean_cindex), hjust = 0,
           size = 2.2, colour = ink) +
  annotate("text", x = 26, y = 25.8,
           label = "hdWGCNA + DE + mechanics", hjust = 0,
           size = 1.85, colour = ink) +
  annotate("text", x = 26, y = 23.2, label = "54 candidates  >  21 qualified  >  19 shared",
           hjust = 0, size = 1.65, colour = muted) +
  annotate("text", x = 26, y = 20.3, label = "101 tested  |  89 evaluable", hjust = 0,
           size = 2.15, fontface = "bold", colour = plum_dark) +
  annotate("text", x = 26, y = 17.7, label = "10-fold CV + external validation", hjust = 0,
           size = 1.95, colour = muted) +
  arrow_seg(36, 39.3, 19.4, col = plum_dark) +
  annotate("text", x = 48.0, y = 29.2, label = "Four-gene\nprognostic program",
           size = 2.55, lineheight = 0.95, fontface = "bold", colour = ink) +
  annotate("label", x = c(44, 51, 44, 51), y = c(23.8, 23.8, 19.5, 19.5),
           label = c("VEGFA", "LAMB1", "RAC1", "PLOD1"), size = 2.4,
           fontface = "bold.italic", linewidth = 0.3,
           fill = c("#F6E4E3", plum_light, "#DCEBE8", "#F6EDD9"),
           colour = c("#9D4247", plum_dark, "#2F7773", "#85651F")) +
  annotate("text", x = 47.5, y = 14.1,
           label = "Risk stratification in TCGA-LIHC\nand GSE14520",
           size = 2.3, lineheight = 1.0, colour = muted)

# Clinical, computational and experimental validation.
p <- p +
  annotate("text", x = 90.2, y = 64.2, label = "Clinical and systems-level characterization",
           size = 2.8, fontface = "bold", colour = ink) +
  annotate("rect", xmin = c(66, 79.2, 92.4, 105.6), xmax = c(77.6, 90.8, 104, 117.2),
           ymin = 55.2, ymax = 61.5,
           fill = c("#F5E5E4", "#E8DDEB", "#DDECE9", "#F5ECD8"),
           colour = c("#B24D52", plum, teal, "#9A7628"), linewidth = 0.35) +
  annotate("text", x = c(71.8, 85, 98.2, 111.4), y = 59.5,
           label = c("Clinical", "Pathways", "Immune", "Mutation"),
           size = 2.15, fontface = "bold",
           colour = c("#9D4247", plum_dark, "#2F7773", "#85651F")) +
  annotate("text", x = c(71.8, 85, 98.2, 111.4), y = 56.8,
           label = c("Cox + nomogram", "GSEA + GSVA", "CIBERSORT + checkpoints", "TMB + oncoplot"),
           size = 1.55, colour = ink) +
  annotate("text", x = 90.2, y = 52.2,
           label = "Risk programme linked to stage, pathways and immune context",
           size = 1.95, colour = muted) +
  annotate("segment", x = 64, xend = 116.5, y = 50.3, yend = 50.3,
           linewidth = 0.45, colour = "#D8D3CA") +
  annotate("text", x = 90.2, y = 47.4, label = "Orthogonal causal checks",
           size = 2.8, fontface = "bold", colour = ink) +
  annotate("rect", xmin = 66.2, xmax = 90.2, ymin = 37.3, ymax = 44.8,
           fill = "#F4EEF5", colour = "#B79ABA", linewidth = 0.4) +
  annotate("rect", xmin = 93.2, xmax = 117.2, ymin = 37.3, ymax = 44.8,
           fill = "#F3F2F2", colour = "#B8B5B8", linewidth = 0.4) +
  annotate("text", x = 78.2, y = 42.9, label = "Virtual perturbation",
           size = 2.25, fontface = "bold", colour = plum_dark) +
  annotate("text", x = 78.2, y = 39.8,
           label = "scTenifoldKnk + Geneformer\nno FDR-supported network neighbour",
           size = 1.75, lineheight = 1.0, colour = muted) +
  annotate("text", x = 105.2, y = 42.9, label = "Mendelian randomization",
           size = 2.25, fontface = "bold", colour = ink) +
  annotate("text", x = 105.2, y = 39.8,
           label = "no additional causal support\nLAMB1 lacked eligible instruments",
           size = 1.75, lineheight = 1.0, colour = muted) +
  annotate("segment", x = 64, xend = 116.5, y = 34.8, yend = 34.8,
           linewidth = 0.45, colour = "#D8D3CA") +
  annotate("text", x = 90.2, y = 31.8, label = "Functional and pharmacological validation",
           size = 2.8, fontface = "bold", colour = ink) +
  fibroblast(69.5, 24.7, coral, 0.72) +
  annotate("text", x = 69.5, y = 28.0, label = "si-LAMB1", size = 2.15,
           fontface = "bold", colour = plum_dark) +
  arrow_seg(73, 77, 24.7) +
  annotate("segment", x = c(79, 81, 83), xend = c(79, 81, 83), y = 21.8,
           yend = c(26.0, 24.8, 23.5), linewidth = 1.05, colour = coral,
           lineend = "round") +
  annotate("text", x = 81, y = 19.5, label = "migration + p-FAK reduced",
           size = 1.8, colour = muted) +
  annotate("text", x = 94.5, y = 28.0, label = "Drug prediction", size = 2.15,
           fontface = "bold", colour = ink) +
  annotate("point", x = c(91.5, 93.8, 96.1), y = c(24.5, 25.5, 23.7),
           size = c(2.5, 2.1, 2.3), shape = 21,
           fill = c(coral, plum, teal), colour = "white", stroke = 0.35) +
  arrow_seg(98.5, 102, 24.7) +
  annotate("text", x = 107, y = 26.4, label = "Navitoclax-LAMB1",
           size = 2.15, fontface = "bold", colour = plum_dark) +
  annotate("text", x = 107, y = 23.8, label = "docking + MD", size = 1.8, colour = muted) +
  arrow_seg(112.5, 115.4, 22.3, yend = 19.5) +
  annotate("text", x = 107, y = 16.8,
           label = "combined treatment lowers viability",
           size = 1.8, colour = ink) +
  annotate("text", x = 90.2, y = 9.2,
           label = "HMS links spatial ECM remodelling to prognosis;\nLAMB1 provides functional and treatment-response evidence",
           size = 1.85, lineheight = 1.0, fontface = "bold", colour = "#5E485E") +
  annotate("text", x = 90.2, y = 6.4,
           label = "Negative perturbation/MR results and predicted target engagement\nlimit causal and direct-binding claims",
           size = 1.45, lineheight = 1.0, colour = muted)

# Overall reading direction.
p <- p +
  arrow_seg(28.9, 29.8, 56.5) +
  arrow_seg(45, 45, 41.7, 40.2) +
  arrow_seg(60.4, 61.7, 22.0) +
  coord_cartesian(xlim = c(0, 120), ylim = c(0, 78), clip = "off") +
  theme_void(base_family = "Helvetica") +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(5, 5, 5, 5))

save_pub_r(p, out, width_mm = 183, height_mm = 119, dpi = 600)
message(sprintf("Written %s.[svg|pdf|png]", out))
message(sprintf("Benchmark: %d configurations; %d evaluable; %d not evaluable",
                nrow(bm), sum(bm$evaluable), sum(!bm$evaluable)))
