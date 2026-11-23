#!/usr/bin/env Rscript
# The ten PANEL_AUDIT panels that still needed drawing.
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr)
  library(patchwork); library(scales); library(ggrepel)
})
root <- Sys.getenv("LIHC_ROOT", ".")
proj <- file.path(root, "figures")
source(file.path(proj, "code_main_figures/style.R")); theme_set(theme_nc())
out <- Sys.getenv("NC_MAIN_PANEL_OUT", file.path(proj, "main_figures/enrichment_panels"))
one <- function(p) Sys.glob(file.path(root, p))[[1]]
safe_p <- function(p) vapply(p, function(x) {
  if (is.na(x)) return("italic(P) == NA")
  if (x < 1e-300) return("italic(P) < 10^-300")
  p_plotmath(x)
}, character(1))
CT <- c("Fibroblast", "Endothelial", "Myeloid", "T/NK", "B", "Hepatocyte")

## ---- 1e: six compartments x GO:BP and KEGG -------------------------------
message("1e")
fkey <- c(Fibroblast = "Fibroblast", Endothelial = "Endothelial", Myeloid = "Myeloid",
          `T/NK` = "T_NK", B = "B", Hepatocyte = "Hepatocyte")
enr <- bind_rows(lapply(names(fkey), function(ct) bind_rows(lapply(c("GO_BP", "KEGG"), function(lib)
  read_tsv(one(sprintf("results/block01_*/data/block01_%s_%s.tsv", lib, fkey[[ct]])),
           show_col_types = FALSE) %>%
    mutate(celltype = ct, library = ifelse(lib == "GO_BP", "GO:BP", "KEGG")))))) %>%
  filter(p.adjust < 0.05)
top <- enr %>% group_by(celltype, library) %>% slice_min(p.adjust, n = 2, with_ties = FALSE) %>%
  ungroup() %>% distinct(library, Description)
d1e <- enr %>% semi_join(top, by = c("library", "Description")) %>%
  mutate(celltype = factor(celltype, CT), term = stringr::str_trunc(Description, 42))
p1e <- ggplot(d1e, aes(celltype, reorder(term, -p.adjust))) +
  geom_point(aes(size = Count, colour = -log10(p.adjust))) +
  facet_wrap(~library, scales = "free_y", nrow = 1) +
  scale_colour_gradient(low = "#F2C8BF", high = "#9F1D35", name = expression(-log[10](FDR))) +
  scale_size_continuous(range = c(0.6, 3.2), name = "Genes") +
  labs(x = NULL, y = NULL,
       caption = "Top three terms per compartment and library (BH FDR < 0.05), shown across all six compartments") +
  theme_nc(6) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        axis.text.y = element_text(size = 4.6),
        strip.background = element_rect(fill = NC$strip_light, colour = NA),
        plot.caption = element_text(size = 4.6, colour = "#666666", hjust = 0))
save_pub_r(p1e, file.path(out, "Figure1e_celltype_GO_KEGG_grid"), 172, 70)

## ---- 1h: sample-level TRS, one facet per compartment ----------------------
message("1h")
s <- read_tsv(one("results/block02_*/data/block02_scpagwas_sample_celltype_summary.tsv"),
              show_col_types = FALSE) %>%
  # PVTT and lymph-node samples carry no hcc_control_group and are excluded from the
  # HCC-versus-control comparison throughout Figs. 1 and 2 (see the Fig. 1h legend).
  filter(celltype %in% CT, !is.na(hcc_control_group)) %>%
  mutate(grp = factor(ifelse(hcc_control_group == "HCC", "HCC", "Adjacent normal"),
                      c("Adjacent normal", "HCC")),
         celltype = factor(celltype, CT))
tst <- read_tsv(one("results/block02_*/data/block02_scpagwas_sample_level_celltype_tests.tsv"),
                show_col_types = FALSE) %>% filter(celltype %in% CT) %>%
  mutate(celltype = factor(celltype, CT), lab = safe_p(p_adj_BH))
ytop <- s %>% group_by(celltype) %>% summarise(y = max(trs_mean) * 1.14, .groups = "drop")
tst <- left_join(tst, ytop, by = "celltype")
nlab <- s %>% count(celltype, grp) %>% mutate(l = paste0("n = ", n))
p1h <- ggplot(s, aes(grp, trs_mean, fill = grp)) +
  # The sample-level distributions use the same violin + box + raw-points
  # grammar as the manuscript's reference panel. With only 8-10 samples per
  # group, the violin is deliberately pale and the observations remain primary.
  geom_violin(width = 0.88, trim = TRUE, adjust = 1.1,
              linewidth = 0.35, alpha = 0.42, colour = NC$ink) +
  geom_boxplot(width = 0.18, outlier.shape = NA, linewidth = 0.35,
               alpha = 0.72, colour = NC$ink) +
  geom_jitter(aes(colour = grp), width = 0.10, size = 0.85, alpha = 0.78,
              show.legend = FALSE) +
  geom_text(data = tst, aes(x = 1.5, y = y, label = lab), inherit.aes = FALSE,
            parse = TRUE, fontface = "bold", size = 2.0, vjust = 0) +
  geom_text(data = nlab, aes(grp, -Inf, label = l), inherit.aes = FALSE,
            vjust = -0.6, size = 1.7, colour = "#666666") +
  facet_wrap(~celltype, ncol = 3, scales = "free_y") +
  # grey for adjacent-normal and red for HCC, the same pair l and m use. The blue
  # this replaces was both the wrong weight - two equally loud groups give the eye
  # nowhere to start - and, once e, f and h took indigo for the trait-relevance
  # ramp, the same hue doing two jobs in one figure. Adjacent-normal is the
  # reference, so it is neutral and the accent falls on HCC.
  scale_fill_manual(values = c(`Adjacent normal` = "#AFB5BD", HCC = "#C94F53"),
                    guide = "none") +
  scale_colour_manual(values = c(`Adjacent normal` = "#68707A", HCC = "#9B2F33"),
                      guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.12, 0.18))) +
  labs(x = NULL, y = "Sample mean trait-relevance score (TRS)") + theme_nc(6.4) +
  theme(strip.background = element_rect(fill = NC$strip_light, colour = NA),
        axis.text.x = element_text(size = 5.6),
        panel.grid.major.y = element_line(colour = "#D0D0D0", linewidth = 0.25,
                                          linetype = "22"),
        panel.spacing = unit(2.4, "mm"))
save_pub_r(p1h, file.path(out, "Figure1h_sample_TRS_grid"), 150, 100)

## ---- 1p: key-cell nomination evidence, bar + open-circle display ---------
message("1p")
ev <- read_tsv(one("results/block03_*/data/block03_key_cell_evidence_table.tsv"),
               show_col_types = FALSE) %>%
  mutate(celltype = factor(celltype,
                           rev(c("Fibroblast", "Endothelial", "Hepatocyte",
                                 "Myeloid", "B", "T/NK"))))

# Mechanical activity is the principal bar. The two independent nomination
# criteria are shown as open circles on the same raw-difference axis, matching
# the compact bar-and-ring visual grammar used in the reference panel.
p1p <- ggplot(ev, aes(y = celltype)) +
  annotate("rect", xmin = -Inf, xmax = Inf,
           ymin = as.numeric(ev$celltype[ev$celltype == "Fibroblast"]) - 0.46,
           ymax = as.numeric(ev$celltype[ev$celltype == "Fibroblast"]) + 0.46,
           fill = NC$HMS, alpha = 0.09) +
  geom_vline(xintercept = 0, colour = "#505050", linewidth = 0.4) +
  geom_col(aes(x = mech_delta_hcc_control, fill = "Mechanical activity"),
           width = 0.58, colour = NA) +
  geom_point(aes(x = prop_delta_hcc_control, colour = "Abundance"),
             shape = 21, fill = "white", size = 2.8, stroke = 0.85) +
  geom_point(aes(x = trs_delta_hcc_control, colour = "TRS"),
             shape = 21, fill = "white", size = 2.8, stroke = 0.85) +
  annotate("text", x = max(ev$mech_delta_hcc_control) * 1.03,
           y = as.numeric(ev$celltype[ev$celltype == "Fibroblast"]),
           label = "key", colour = NC$HMS, fontface = "bold",
           hjust = 0, size = 2.2) +
  scale_fill_manual(values = c(`Mechanical activity` = NC$HMS), name = NULL) +
  scale_colour_manual(values = c(`Abundance` = "#3E83C5", `TRS` = "#67A93C"),
                      name = NULL) +
  scale_x_continuous(position = "top", expand = expansion(mult = c(0.08, 0.16))) +
  labs(x = "HCC - control evidence (raw difference)", y = NULL,
       title = "Key-cell nomination") +
  theme_nc(7) +
  theme(panel.grid.major.x = element_line(colour = "#D0D0D0", linewidth = 0.35),
        panel.grid.minor.x = element_blank(),
        axis.line.x.bottom = element_blank(), axis.ticks.x.bottom = element_blank(),
        axis.text.y = element_text(size = 6.4),
        legend.position = "bottom", legend.direction = "horizontal",
        legend.key.width = unit(4.0, "mm"),
        plot.title = element_text(hjust = 0.5))

save_pub_r(p1p, file.path(out, "Figure1p_key_cell_nomination"), 92, 78)

ev_long <- ev %>%
  select(celltype, prop_delta_hcc_control, trs_delta_hcc_control,
         mech_delta_hcc_control) %>%
  pivot_longer(-celltype, names_to = "metric", values_to = "delta") %>%
  mutate(metric = factor(metric,
                         c("prop_delta_hcc_control", "trs_delta_hcc_control",
                           "mech_delta_hcc_control"),
                         c("Abundance", "TRS", "Mechanical activity")),
         direction = factor(ifelse(delta >= 0, "Higher in HCC", "Lower in HCC"),
                            c("Higher in HCC", "Lower in HCC")))

p1p_lollipop <- ggplot(ev_long, aes(y = celltype)) +
  annotate("rect", xmin = -Inf, xmax = Inf,
           ymin = as.numeric(ev$celltype[ev$celltype == "Fibroblast"]) - 0.46,
           ymax = as.numeric(ev$celltype[ev$celltype == "Fibroblast"]) + 0.46,
           fill = NC$HMS, alpha = 0.09) +
  geom_vline(xintercept = 0, colour = "#777777", linewidth = 0.38) +
  geom_segment(aes(x = 0, xend = delta, yend = celltype, colour = direction),
               linewidth = 1.15, lineend = "round") +
  geom_point(aes(x = delta, colour = direction), size = 2.7) +
  facet_grid(. ~ metric, scales = "free_x") +
  scale_colour_manual(values = c(`Higher in HCC` = NC$HMS,
                                 `Lower in HCC` = NC$LMS), name = NULL) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3),
                     labels = scales::label_number(accuracy = 0.01),
                     expand = expansion(mult = c(0.22, 0.22))) +
  labs(x = "HCC - control difference", y = NULL,
       title = "Key-cell nomination evidence") +
  theme_nc(7) +
  theme(strip.background = element_rect(fill = NC$strip_light, colour = NA),
        strip.text = element_text(size = 6.7, face = "bold"),
        panel.grid.major.x = element_line(colour = "#D5D5D5", linewidth = 0.3,
                                          linetype = "22"),
        panel.grid.minor = element_blank(),
        panel.spacing.x = unit(4, "mm"),
        axis.text.y = element_text(size = 6.4),
        legend.position = "bottom", legend.direction = "horizontal",
        plot.title = element_text(hjust = 0.5))

save_pub_r(p1p_lollipop,
           file.path(out, "Figure1p_key_cell_nomination_lollipop_candidate"),
           150, 76)

ev_matrix <- ev_long %>%
  group_by(metric) %>%
  mutate(relative_delta = delta / max(abs(delta), na.rm = TRUE)) %>%
  ungroup()

# Candidate B: compact signed evidence matrix. Colour is normalized within each
# metric because abundance, TRS and mechanical activity use different units;
# printed values remain the untransformed HCC-minus-control differences.
p1p_matrix <- ggplot(ev_matrix, aes(metric, celltype)) +
  geom_tile(aes(fill = relative_delta), colour = "white", linewidth = 1.2) +
  geom_text(aes(label = sprintf("%+.3f", delta),
                colour = abs(relative_delta) > 0.58),
            size = 2.35, fontface = "bold") +
  annotate("rect", xmin = 0.50, xmax = 3.50,
           ymin = as.numeric(ev$celltype[ev$celltype == "Fibroblast"]) - 0.50,
           ymax = as.numeric(ev$celltype[ev$celltype == "Fibroblast"]) + 0.50,
           fill = NA, colour = NC$HMS, linewidth = 0.8) +
  scale_fill_gradient2(low = "#4E86B5", mid = "#F7F7F7", high = "#C94F53",
                       midpoint = 0, limits = c(-1, 1),
                       name = "Relative evidence") +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = NC$ink),
                      guide = "none") +
  labs(x = NULL, y = NULL, title = "Key-cell nomination evidence",
       subtitle = "Values are raw HCC - control differences") +
  coord_fixed(ratio = 0.58) +
  theme_nc(7) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(face = "bold", size = 6.5),
        axis.text.y = element_text(size = 6.4),
        panel.grid = element_blank(),
        # the colour bar has to fit inside the canvas together with the title and
        # subtitle; at 13 mm its lower label fell off the bottom edge
        legend.position = "right", legend.key.height = unit(8, "mm"),
        legend.key.width = unit(2.6, "mm"),
        legend.title = element_text(size = 5.8), legend.text = element_text(size = 5.4),
        plot.title = element_text(hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, size = 5.8))

save_pub_r(p1p_matrix,
           file.path(out, "Figure1p_key_cell_nomination_matrix_candidate"),
           105, 72)

# Candidate C: dot matrix, with circle area encoding within-metric magnitude and
# fill encoding direction. Raw differences are printed beside the circles.
p1p_bubble <- ggplot(ev_matrix, aes(metric, celltype)) +
  geom_point(aes(size = abs(relative_delta), fill = relative_delta),
             shape = 21, colour = "white", stroke = 0.45) +
  geom_text(aes(label = sprintf("%+.3f", delta)), nudge_y = -0.30,
            size = 1.9, colour = NC$ink) +
  annotate("rect", xmin = 0.52, xmax = 3.48,
           ymin = as.numeric(ev$celltype[ev$celltype == "Fibroblast"]) - 0.48,
           ymax = as.numeric(ev$celltype[ev$celltype == "Fibroblast"]) + 0.48,
           fill = NA, colour = NC$HMS, linewidth = 0.75) +
  scale_fill_gradient2(low = "#4E86B5", mid = "#F7F7F7", high = "#C94F53",
                       midpoint = 0, limits = c(-1, 1), guide = "none") +
  scale_size_continuous(range = c(3.2, 9.0), limits = c(0, 1), guide = "none") +
  labs(x = NULL, y = NULL, title = "Key-cell nomination evidence",
       subtitle = "Circle area: relative magnitude; labels: raw difference") +
  coord_fixed(ratio = 0.72, clip = "off") +
  theme_nc(7) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(face = "bold", size = 6.5),
        axis.text.y = element_text(size = 6.4),
        panel.grid.major = element_line(colour = "#E3E3E3", linewidth = 0.35),
        panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, size = 5.8))

save_pub_r(p1p_bubble,
           file.path(out, "Figure1p_key_cell_nomination_bubble_candidate"),
           105, 76)

# Candidate D: a wide 3 x 6 evidence strip designed for the actual lower-right
# slot in Figure 1. This avoids adding another bar chart or dot plot to an already
# dense figure and keeps all raw values readable at the assembled panel size.
ev_wide <- ev_matrix %>%
  mutate(celltype_wide = factor(as.character(celltype),
                                c("Fibroblast", "Endothelial", "Hepatocyte",
                                  "Myeloid", "B", "T/NK")))
p1p_wide <- ggplot(ev_wide, aes(celltype_wide, metric)) +
  geom_tile(aes(fill = relative_delta), colour = "white", linewidth = 1.0) +
  geom_text(aes(label = sprintf("%+.3f", delta),
                colour = abs(relative_delta) > 0.58),
            size = 1.85, fontface = "bold") +
  annotate("rect",
           xmin = 0.50, xmax = 1.50,
           ymin = 0.50, ymax = 3.50,
           fill = NA, colour = NC$HMS, linewidth = 0.75) +
  scale_fill_gradient2(low = "#4E86B5", mid = "#F7F7F7", high = "#C94F53",
                       midpoint = 0, limits = c(-1, 1),
                       name = "Within-metric\nrelative difference") +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = NC$ink),
                      guide = "none") +
  labs(x = NULL, y = NULL, title = "Key-cell nomination evidence") +
  guides(fill = guide_colorbar(direction = "horizontal", title.position = "top",
                               barwidth = unit(27, "mm"),
                               barheight = unit(2.0, "mm"))) +
  theme_nc(6.2) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(size = 5.4, angle = 25, hjust = 1),
        axis.text.y = element_text(size = 5.6, face = "bold"),
        panel.grid = element_blank(),
        legend.position = "bottom", legend.title = element_text(size = 5.2),
        legend.text = element_text(size = 4.8),
        plot.title = element_text(size = 7, hjust = 0.5),
        plot.margin = margin(2, 3, 2, 3))

save_pub_r(p1p_wide,
           file.path(out, "Figure1p_key_cell_nomination_wide_matrix_candidate"),
           112, 52)

## ---- 1l: five-algorithm concordance ---------------------------------------
message("1l")
ms <- read_tsv(one("results/block03_*/data/block03_method_celltype_summary.tsv"), show_col_types = FALSE) %>%
  filter(celltype %in% CT) %>% group_by(method) %>%
  mutate(z = as.numeric(scale(mean_score))) %>% ungroup() %>%
  mutate(celltype = factor(celltype, CT))
mlev <- intersect(c("AUCell", "UCell", "singscore", "ssGSEA", "AddModuleScore", "Composite"),
                  unique(ms$method))
ms <- ms %>% filter(method %in% mlev) %>% mutate(method = factor(method, mlev))
p1l_a <- ggplot(ms, aes(method, celltype, fill = z)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%.2f", z),
                colour = ifelse(abs(z) >= 0.85, "white", "#2B2B2B")),
            size = 1.65) +
  scale_colour_identity() +
  # Warm diverging scale: gold for negative values and coral for positive values.
  scale_fill_gradient2(low = "#E2B84F", mid = "#FFF9F0", high = "#D65F63", midpoint = 0,
                       name = "Within-method\nz score",
                       guide = guide_colourbar(display = "rectangles")) +
  labs(x = NULL, y = NULL, title = "Compartment ranking by method") +
  theme_nc(6.2) + theme(axis.text.x = element_text(angle = 35, hjust = 1),
                        axis.line = element_blank(), axis.ticks = element_blank())
cells <- read_tsv(one("results/block03_*/data/block03_mechanical_activity_scores_per_cell.tsv.gz"),
                  show_col_types = FALSE)
meth5 <- intersect(c("AUCell", "UCell", "singscore", "ssGSEA", "AddModuleScore"), names(cells))
cm <- suppressWarnings(cor(as.matrix(cells[, meth5]), method = "spearman",
                           use = "pairwise.complete.obs"))
cl <- as.data.frame(as.table(cm))
names(cl) <- c("a", "b", "rho")
cl <- cl %>% mutate(a = factor(a, meth5), b = factor(b, rev(meth5)))
p1l_b <- ggplot(cl, aes(a, b, fill = rho)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%.2f", rho),
                colour = ifelse(rho > 0.58, "white", "#2B2B2B")), size = 1.7) +
  scale_colour_identity() +
  # sequential, not diverging: every correlation here is positive (0.08 to 1.00),
  # and a red-blue scale centred on 0.5 would present 0.5 as a neutral value that
  # the quantity does not have. The diverging scale stays on the z-score heatmap
  # beside it, where zero really is the centre.
  # Agreement increases from warm white through peach and coral to berry red.
  scale_fill_gradientn(colours = c("#FFF8F3", "#FDE2D5", "#F8B9A8", "#EE877C",
                                   "#D85B62", "#A6324E"),
                       limits = c(0, 1), name = "Spearman",
                       guide = guide_colourbar(display = "rectangles")) +
  labs(x = NULL, y = NULL,
       title = sprintf("Cell-level agreement (n = %s cells)", comma(nrow(cells)))) +
  theme_nc(6.2) + theme(axis.text.x = element_text(angle = 35, hjust = 1),
                        axis.line = element_blank(), axis.ticks = element_blank())
# Third sub-panel: per-cell composite-score distributions.
CTo <- cells %>% filter(celltype %in% CT) %>%
  mutate(celltype = factor(celltype, rev(CT)))
med <- CTo %>% group_by(celltype) %>% summarise(m = median(Scoring), .groups = "drop")
p1l_c <- ggplot(CTo, aes(Scoring, celltype,
                         fill = celltype == "Fibroblast")) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.2, alpha = 0.85,
              colour = "#555555") +
  geom_point(data = med, aes(m, celltype), inherit.aes = FALSE, size = 1.2,
             colour = "#111111") +
  scale_fill_manual(values = c(`TRUE` = NC$HMS, `FALSE` = "#C9C9C9"), guide = "none") +
  labs(x = "Composite mechanical score", y = NULL,
       title = "Per-cell score distribution") +
  theme_nc(6.2)
save_pub_r(p1l_a | p1l_b | p1l_c,
           file.path(out, "Figure1l_five_algorithm_concordance"), 183, 62)

## ---- 2d: three-state markers ----------------------------------------------
message("2d")
mk <- read_tsv(one("results/block04_*/data/block04_state_findallmarkers.tsv"), show_col_types = FALSE) %>%
  filter(p_val_adj < 0.05, avg_log2FC > 0) %>%
  mutate(cluster = factor(cluster, c("LMS", "MMS", "HMS")))
sel <- mk %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 6, with_ties = FALSE) %>%
  ungroup() %>% arrange(cluster, desc(avg_log2FC))
d2d <- mk %>% filter(gene %in% sel$gene) %>%
  mutate(gene = factor(gene, rev(unique(sel$gene))))
p2d <- ggplot(d2d, aes(cluster, gene)) +
  geom_point(aes(size = pct.1, colour = avg_log2FC)) +
  scale_colour_gradient(low = "#F2E3DF", high = "#9F1D35", name = expression(log[2]~FC)) +
  scale_size_continuous(range = c(0.5, 3), labels = percent_format(accuracy = 1),
                        name = "Cells expressing") +
  labs(x = NULL, y = NULL,
       caption = "Top ten state markers per state (Wilcoxon, BH-adjusted P < 0.05)") +
  theme_nc(6.2) +
  theme(axis.text.y = element_text(size = 4.8, face = "italic"),
        plot.caption = element_text(size = 4.6, colour = "#666666", hjust = 0))
save_pub_r(p2d, file.path(out, "Figure2d_state_marker_dotplot"), 62, 88)

## ---- 2i: volcano + top HMS-up genes ---------------------------------------
message("2i")
dg <- read_tsv(one("results/block04_*/data/block04_hms_vs_lms_deg.tsv"), show_col_types = FALSE) %>%
  mutate(fdr = p_val_adj, lp = -log10(pmax(fdr, 1e-300)),
         cls = case_when(fdr < 0.05 & avg_log2FC >= 0.5 ~ "HMS up",
                         fdr < 0.05 & avg_log2FC <= -0.5 ~ "LMS up", TRUE ~ "n.s."))
lab <- dg %>% filter(cls != "n.s.") %>% group_by(cls) %>%
  slice_max(abs(avg_log2FC), n = 8, with_ties = FALSE) %>% ungroup()
p2i_a <- ggplot(dg, aes(avg_log2FC, lp, colour = cls)) +
  geom_hline(yintercept = -log10(0.05), linetype = "22", linewidth = 0.3, colour = "#999999") +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "22", linewidth = 0.3, colour = "#999999") +
  geom_point(size = 0.45, alpha = 0.7) +
  geom_text_repel(data = lab, aes(label = gene), size = 1.7, max.overlaps = 25,
                  segment.size = 0.18, fontface = "italic", show.legend = FALSE) +
  scale_colour_manual(values = c(`HMS up` = NC$HMS, `LMS up` = NC$LMS, `n.s.` = "#CCCCCC"),
                      name = NULL) +
  labs(x = "log2 fold change (HMS vs LMS)", y = "-log10 FDR") +
  theme_nc(6.4) + theme(legend.position = "bottom")
t15 <- dg %>% filter(cls == "HMS up") %>% slice_max(avg_log2FC, n = 15, with_ties = FALSE)
p2i_b <- ggplot(t15, aes(avg_log2FC, reorder(gene, avg_log2FC), fill = lp)) +
  geom_col(width = 0.72) +
  scale_fill_gradient(low = "#F2C8BF", high = "#9F1D35", name = "-log10 FDR") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "log2 FC", y = NULL, title = "Top 15 HMS-up genes") +
  theme_nc(6.4) + theme(axis.text.y = element_text(face = "italic", size = 5.4))
save_pub_r((p2i_a | p2i_b) + plot_layout(widths = c(1.25, 1)),
           file.path(out, "Figure2i_volcano_top15"), 165, 78)

## ---- 2j: CytoTRACE2 by state + mechanical vs potency ----------------------
message("2j")
cy <- read_tsv(one("results/block05_*/data/block05_key_cell_scores_with_cytotrace_monocle2.tsv.gz"),
               show_col_types = FALSE) %>%
  mutate(MechanicalState = factor(MechanicalState, c("LMS", "MMS", "HMS")))
kw <- kruskal.test(CytoTRACE2_Score ~ MechanicalState, data = cy)
p2j_a <- ggplot(cy, aes(MechanicalState, CytoTRACE2_Score, fill = MechanicalState)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.25, alpha = 0.82) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", linewidth = 0.3) +
  annotate("label", x = 2, y = max(cy$CytoTRACE2_Score, na.rm = TRUE) * 1.04,
           label = safe_p(kw$p.value), parse = TRUE, fill = "white",
           label.size = 0.2, size = 2.0) +
  scale_fill_manual(values = c(LMS = NC$LMS, MMS = NC$MMS, HMS = NC$HMS), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.14))) +
  labs(x = NULL, y = "CytoTRACE2 score", title = "Differentiation potential") + theme_nc(6.4)
rr <- suppressWarnings(cor.test(cy$Scoring, cy$CytoTRACE2_Score, method = "spearman"))
p2j_b <- ggplot(cy, aes(Scoring, CytoTRACE2_Score)) +
  geom_point(aes(colour = MechanicalState), size = 0.35, alpha = 0.55) +
  geom_smooth(method = "loess", se = TRUE, colour = "#222222", linewidth = 0.5, span = 0.8) +
  scale_colour_manual(values = c(LMS = NC$LMS, MMS = NC$MMS, HMS = NC$HMS), name = "State") +
  labs(x = "Composite mechanical score", y = "CytoTRACE2 score",
       title = "Mechanical activity vs potential",
       subtitle = sprintf("rho = %+.3f, n = %s cells", unname(rr$estimate), comma(nrow(cy)))) +
  theme_nc(6.4) + theme(legend.position = "bottom")
save_pub_r((p2j_a | p2j_b) + plot_layout(widths = c(0.85, 1.15)),
           file.path(out, "Figure2j_cytotrace_grid"), 165, 72)

## ---- 2l: DDRTree with direction arrow -------------------------------------
message("2l")
dd <- read_tsv(one("results/block05_*/data/block05_monocle2_ddrtree_coordinates_edges.tsv"),
               show_col_types = FALSE)
cl2 <- dd %>% filter(record_type == "cell") %>%
  left_join(cy %>% select(Cell, MechanicalState), by = c("id" = "Cell"))
ed <- dd %>% filter(record_type != "cell", !is.na(xend))
ends <- cl2 %>% filter(!is.na(pseudotime)) %>%
  summarise(x0 = median(x[pseudotime <= quantile(pseudotime, 0.05)]),
            y0 = median(y[pseudotime <= quantile(pseudotime, 0.05)]),
            x1 = median(x[pseudotime >= quantile(pseudotime, 0.95)]),
            y1 = median(y[pseudotime >= quantile(pseudotime, 0.95)]))
p2l <- ggplot() +
  geom_segment(data = ed, aes(x, y, xend = xend, yend = yend),
               colour = "#555555", linewidth = 0.3) +
  geom_point(data = cl2, aes(x, y, colour = MechanicalState), size = 0.5, alpha = 0.8) +
  geom_curve(data = ends, aes(x = x0, y = y0, xend = x1, yend = y1), inherit.aes = FALSE,
             colour = NC$accent, linewidth = 0.7, curvature = 0.18,
             arrow = arrow(length = unit(2.2, "mm"), type = "closed")) +
  geom_label(data = ends, aes(x = (x0 + x1) / 2, y = (y0 + y1) / 2, label = "LMS to HMS"),
             inherit.aes = FALSE, colour = NC$accent, fill = alpha("white", 0.9),
             label.size = 0, size = 2.1, fontface = "bold") +
  scale_colour_manual(values = c(LMS = NC$LMS, MMS = NC$MMS, HMS = NC$HMS), name = "State") +
  labs(x = "DDRTree 1", y = "DDRTree 2") + theme_nc(6.4) +
  theme(legend.position = "bottom")
save_pub_r(p2l, file.path(out, "Figure2l_DDRTree_direction"), 90, 80)

## ---- 4c: niche-level abundance by state and site --------------------------
message("4c")
nf <- Sys.glob(file.path(root, "results/block10_*/results/cell2location_current_block04_12sample_v1",
                         "HCC-*", "*_niche_HMS_MMS_LMS_abundance.tsv"))
nd <- bind_rows(lapply(nf, function(f) read_tsv(f, show_col_types = FALSE) %>%
  transmute(sample = as.character(sample), site = as.character(site),
            state = as.character(state), ab = as.numeric(niche_mean_abundance)))) %>%
  mutate(state = factor(state, c("LMS", "MMS", "HMS")),
         site = factor(site, c("AdjacentNormal", "L", "Tumor"),
                       c("Adjacent normal", "Margin", "Tumour")))
kw4 <- nd %>% group_by(site) %>%
  summarise(p = kruskal.test(ab ~ state)$p.value, y = max(ab) * 1.02, .groups = "drop") %>%
  mutate(lab = safe_p(p))
nsp <- nd %>% count(site) %>% mutate(l = paste0("n = ", comma(n / 3), " spots"))
p4c <- ggplot(nd, aes(state, ab, fill = state)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.22, alpha = 0.82) +
  geom_boxplot(width = 0.14, outlier.shape = NA, fill = "white", linewidth = 0.26) +
  geom_label(data = kw4, aes(x = 2, y = y, label = lab), inherit.aes = FALSE, parse = TRUE,
             fill = "white", label.size = 0.2, size = 1.95) +
  geom_text(data = nsp, aes(x = 2, y = -Inf, label = l), inherit.aes = FALSE,
            vjust = -0.7, size = 1.75, colour = "#666666") +
  facet_wrap(~site, nrow = 1) +
  scale_fill_manual(values = c(LMS = NC$LMS, MMS = NC$MMS, HMS = NC$HMS), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.10, 0.12))) +
  labs(x = NULL, y = "Niche-mean cell2location abundance") + theme_nc(6.4) +
  theme(strip.background = element_rect(fill = NC$strip_light, colour = NA))
save_pub_r(p4c, file.path(out, "Figure4c_niche_state_abundance"), 130, 68)

## ---- 5g: 101-model benchmark ----------------------------------------------
message("5g")
bm <- read_tsv(one("results/block15_*/data/block15_model_benchmark.tsv"), show_col_types = FALSE) %>%
  filter(is.finite(mean_cindex))
sel_id <- bm$model_id[which.max(bm$mean_cindex)]
t15m <- bm %>% slice_max(mean_cindex, n = 15, with_ties = FALSE) %>%
  mutate(label = stringr::str_trunc(label, 34), is_sel = model_id == sel_id)
p5g_a <- ggplot(t15m, aes(mean_cindex, reorder(label, mean_cindex), fill = is_sel)) +
  geom_col(width = 0.72) +
  scale_fill_manual(values = c(`TRUE` = NC$HMS, `FALSE` = "#C7C7C7"), guide = "none") +
  coord_cartesian(xlim = c(0.5, max(t15m$mean_cindex) * 1.02)) +
  labs(x = "Mean C-index", y = NULL, title = "Top 15 of 101 configurations") +
  theme_nc(6.2) + theme(axis.text.y = element_text(size = 4.8))
p5g_b <- ggplot(bm, aes(mean_cindex)) +
  geom_histogram(bins = 26, fill = "#BCCBD8", colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = max(bm$mean_cindex), colour = NC$HMS, linewidth = 0.6) +
  annotate("text", x = max(bm$mean_cindex), y = Inf, label = "Selected", colour = NC$HMS,
           hjust = 1.1, vjust = 1.6, size = 1.9) +
  labs(x = "Mean C-index", y = "Configurations",
       title = sprintf("Distribution (n = %d evaluable)", nrow(bm))) + theme_nc(6.2)
p5g_c <- ggplot(bm, aes(reorder(family, mean_cindex, median), mean_cindex)) +
  geom_boxplot(width = 0.6, outlier.size = 0.4, linewidth = 0.3, fill = "#E6ECF2") +
  coord_flip() + labs(x = NULL, y = "Mean C-index", title = "By algorithm family") +
  theme_nc(6.2) + theme(axis.text.y = element_text(size = 4.8))
save_pub_r(p5g_a | (p5g_b / p5g_c), file.path(out, "Figure5g_model_benchmark"), 120, 50)

## ---- 8i: MD trajectory summary --------------------------------------------
message("8i")
md <- read_tsv(one("results/block27_*/data/block27_md_metrics_timeseries.tsv"), show_col_types = FALSE)
roll <- function(v, k = 40) stats::filter(v, rep(1 / k, k), sides = 2)
md2 <- md %>% transmute(time_ns,
                        `Protein C-alpha RMSD (A)` = protein_CA_RMSD_A,
                        `Radius of gyration (A)` = Rg_A,
                        `Hydrogen-bond count` = hbond_count) %>%
  pivot_longer(-time_ns, names_to = "metric", values_to = "v") %>%
  group_by(metric) %>% mutate(sm = as.numeric(roll(v))) %>% ungroup() %>%
  mutate(metric = factor(metric, c("Protein C-alpha RMSD (A)", "Radius of gyration (A)",
                                   "Hydrogen-bond count")))
p8i <- ggplot(md2, aes(time_ns)) +
  geom_line(aes(y = v), colour = "#BBBBBB", linewidth = 0.2) +
  geom_line(aes(y = sm, colour = metric), linewidth = 0.7, na.rm = TRUE) +
  facet_wrap(~metric, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = c("#C94F53", "#56A057", "#3F6FB0"), guide = "none") +
  labs(x = "Time (ns)", y = NULL,
       caption = "100-ns simulation; thin grey lines are the raw trajectory, thick lines a 40-frame (2-ns) rolling mean") +
  theme_nc(6.4) +
  theme(strip.background = element_rect(fill = NC$strip_light, colour = NA),
        plot.caption = element_text(size = 4.6, colour = "#666666", hjust = 0))
save_pub_r(p8i, file.path(out, "Figure8i_MD_trajectory_grid"), 183, 56)
message("done: 10 panels")
