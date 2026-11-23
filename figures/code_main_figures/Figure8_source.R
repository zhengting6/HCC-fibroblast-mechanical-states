## Figure 8: computational prioritization and LAMB1-associated Navitoclax response.
## Navitoclax-LAMB1 computational prioritization and functional response:
## drug-sensitivity prediction, exploratory GraphBAN ranking,
## drug-gene network, molecular docking and 100-ns molecular dynamics
## (Block 24-27), plus the wet-lab CCK-8 drug-response panel.
## Self-contained (theme + palette + helpers inline).
## Run: Rscript Figure8_source.R
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(dplyr); library(scales); library(data.table)
  library(png); library(jpeg); library(grid); library(cowplot)
})
ROOT <- Sys.getenv("LIHC_ROOT", ".")
gp <- function(p) Sys.glob(file.path(ROOT, p))[1]
PACKAGE <- file.path(ROOT, "figures")
OUT <- Sys.getenv("NC_FINAL_OUT", unset = file.path(PACKAGE, "main_figures"))
CODE_DIR <- Sys.getenv("NC_FINAL_CODE_DIR", unset = file.path(PACKAGE, "code_main_figures"))
SRC <- file.path(dirname(CODE_DIR), "wetlab_src")
PANEL_OUT <- file.path(OUT, "editable_svg_panels", "Figure8")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(PANEL_OUT, showWarnings = FALSE, recursive = TRUE)

## Use the archived high-resolution wet-lab artwork supplied with the repository.
WETLAB_HIRES <- file.path(SRC, "Fig8_Navitoclax_LAMB1_600dpi.png")
WETLAB_BASE <- file.path(SRC, "Fig8_Navitoclax_LAMB1_base-000.jpg")
WETLAB_FILE <- if (file.exists(WETLAB_BASE)) {
  basename(WETLAB_BASE)
} else if (file.exists(WETLAB_HIRES)) {
  basename(WETLAB_HIRES)
} else {
  "Fig8_Navitoclax_LAMB1_trim.png"
}

MECH <- "#C44E52"
RISK <- c(High = "#C44E52", Low = "#2E8B8B")
MECH_GRAD <- c("#F3ECEA", "#E9C4B4", "#E07B5A", "#C44E52", "#7B2233")

theme_nc <- function(base = 7) theme_classic(base_size = base, base_family = "Arial") +
  theme(axis.line = element_line(linewidth = .35, colour = "black"),
        axis.ticks = element_line(linewidth = .35, colour = "black"),
        axis.text = element_text(colour = "black", size = base - 1),
        plot.title = element_text(size = base + 0.5, face = "plain", hjust = 0),
        plot.subtitle = element_text(size = base - 1.8, face = "plain", hjust = 0,
                                     margin = margin(t = 1, b = 2)),
        legend.title = element_text(size = base - 1.2), legend.text = element_text(size = base - 1.6),
        legend.key.size = unit(3, "mm"), legend.background = element_blank(),
        plot.margin = margin(3, 4, 3, 3), panel.grid = element_blank())
theme_set(theme_nc())

## ---- data ----
dd   <- fread(gp("results/block24_*/data/block24_differential_drugs_p_lt_0.05.tsv"))
dps  <- fread(gp("results/block24_*/data/block24_drug_predictions_by_sample.tsv"))
gb   <- fread(gp("results/block25_*/data/block25_graphban_top10_pairs.tsv"))
dock <- fread(gp("results/block26_*/data/block26_drug_gene_matrix_docking_results.tsv"))
plip <- fread(gp("results/block26_*/data/block26_best_pair_plip_style_interactions.tsv"))
md   <- fread(gp("results/block27_*/data/block27_md_metrics_timeseries.tsv"))
clin <- fread(gp("results/block18_*/data/block18_tcga_survival_clinical_with_scaled_risk.tsv"))
DOCK_COMPLEX_FILE <- file.path(
  CODE_DIR, "structural_src/nav_lamb1_combined.png"
)

## a — representative FDR-significant predicted drug-sensitivity differences.
## There are only seven positive delta values, so all seven are shown rather
## than padding the low-risk side with a negative value.
dd_sig <- dd[FDR < 0.05]
dtop <- rbind(
  dd_sig[delta_median < 0][order(delta_median)][1:min(.N, 8)],
  dd_sig[delta_median > 0][order(-delta_median)][1:min(.N, 8)]
)
dtop[, drug_name := sub("(_[0-9]+)+$", "", drug)]
dtop[grepl("^IAP_", drug), drug_name := "IAP inhibitor"]
dtop[grepl("^JAK1_", drug), drug_name := "JAK1 inhibitor"]
dtop[, drug_name := factor(drug_name, drug_name[order(delta_median)])]
dtop[, sensitivity_label := fifelse(
  delta_median < 0,
  "High-risk sensitive",
  "Low-risk sensitive"
)]
p_a <- ggplot(dtop, aes(delta_median, drug_name, colour = sensitivity_label)) +
  geom_vline(xintercept = 0, colour = "#333", linewidth = .35) +
  geom_point(size = 2) +
  scale_colour_manual(
    values = c("High-risk sensitive" = unname(RISK["High"]),
               "Low-risk sensitive" = unname(RISK["Low"])),
    breaks = c("High-risk sensitive", "Low-risk sensitive"),
    name = NULL
  ) +
  labs(x = "Delta median predicted IC50 (high - low risk)", y = NULL,
       title = "Differential predicted drug sensitivity",
       subtitle = "Representative drugs with BH FDR < 0.05") + theme_nc() +
  theme(
    legend.position = "top",
    legend.text = element_text(size = 3.8),
    legend.key.size = grid::unit(2.2, "mm"),
    legend.spacing.x = grid::unit(1, "mm"),
    axis.text.y = element_text(size = 5.1),
    axis.title.x = element_text(size = 4.4),
    plot.title = element_text(size = 6.0, face = "plain"),
    plot.subtitle = element_text(size = 4.5, face = "plain")
  )

## b — Navitoclax predicted sensitivity by risk group (the lead candidate)
nav <- merge(dps[, .(sample_id, Navitoclax = Navitoclax_1011)], clin[, .(sample_id, risk_group)], by = "sample_id")
nav_stat <- dd[drug == "Navitoclax_1011"][1]
nav_bracket_y <- max(nav$Navitoclax, na.rm = TRUE) + 1.3
p_b <- ggplot(nav, aes(risk_group, Navitoclax, fill = risk_group)) +
  geom_boxplot(width = .5, outlier.shape = NA, linewidth = .3) +
  geom_jitter(aes(colour = risk_group), width = .14, height = 0,
              size = .62, alpha = .42, show.legend = FALSE) +
  annotate("segment", x = 1, xend = 2, y = nav_bracket_y, yend = nav_bracket_y, linewidth = .35) +
  annotate("segment", x = 1, xend = 1, y = nav_bracket_y - .35, yend = nav_bracket_y, linewidth = .35) +
  annotate("segment", x = 2, xend = 2, y = nav_bracket_y - .35, yend = nav_bracket_y, linewidth = .35) +
  annotate("text", x = 1.5, y = nav_bracket_y + .45, label = "****", size = 3) +
  scale_fill_manual(values = RISK, guide = "none") +
  scale_colour_manual(values = RISK, guide = "none") +
  coord_cartesian(ylim = c(0, nav_bracket_y + 1.2), clip = "off") +
  labs(x = "Risk group", y = "Predicted IC50 (Navitoclax)",
       title = "Navitoclax sensitivity by risk",
       subtitle = sprintf("Wilcoxon P = %.2g; BH FDR = %.2g; n = %d/%d",
                          nav_stat$p_value, nav_stat$FDR,
                          nav_stat$n_high, nav_stat$n_low)) + theme_nc()

## c — GraphBAN top-10 drug-gene pairs
gbt <- unique(gb[order(-GraphBAN_score)], by = c("drug_base", "gene"))[1:10]
gbt[, pair := paste0(drug_base, " - ", gene)]
gbt[, pair := factor(pair, rev(pair))]
gbt[, hot := drug_base == "Navitoclax"]
p_c <- ggplot(gbt, aes(GraphBAN_score, pair, colour = hot)) +
  geom_vline(xintercept = 0.7, linetype = 2, colour = "#555", linewidth = .35) +
  geom_segment(aes(x = 0, xend = GraphBAN_score, y = pair, yend = pair), colour = "#DDD", linewidth = .5) +
  geom_point(size = 2.2) +
  scale_colour_manual(values = c(`TRUE` = MECH, `FALSE` = "#888"), guide = "none") +
  scale_x_continuous(limits = c(0, 0.76), breaks = c(0, .2, .4, .6, .7), expand = expansion(mult = c(0, .01))) +
  labs(x = "GraphBAN score", y = NULL, title = "Exploratory GraphBAN ranking") + theme_nc()

## d — docking matrix (3 drugs x 4 genes)
dock[, gene := factor(gene, c("VEGFA", "LAMB1", "RAC1", "PLOD1"))]
best_dock <- dock[which.min(binding_energy_kcal_mol)]
p_d <- ggplot(dock, aes(gene, drug, fill = binding_energy_kcal_mol)) +
  geom_tile(colour = "white", linewidth = .6) +
  geom_tile(data = best_dock, fill = NA, colour = "#222222", linewidth = 1.0) +
  geom_text(aes(label = sprintf("%.1f", binding_energy_kcal_mol)), size = 2.3) +
  scale_fill_gradientn(
    colours = rev(MECH_GRAD),
    breaks = c(-10, -9, -8, -7),
    name = "Binding\nenergy\n(kcal/mol)",
    guide = guide_coloursteps(even.steps = FALSE, show.limits = FALSE)
  ) +
  labs(x = NULL, y = NULL, title = "Molecular docking matrix",
       subtitle = "More negative energy indicates stronger predicted affinity") + theme_nc()

## e — Navitoclax-LAMB1 binding interface: PLIP-style interaction counts by residue
plip[, itype := factor(interaction_type, c("hydrogen bond", "hydrophobic contact", "close contact"))]
res_ord <- plip[, .N, by = residue][order(-N), residue]
plip[, residue := factor(residue, rev(res_ord))]
p_e <- ggplot(plip, aes(residue, fill = itype)) +
  geom_bar(width = .68) + coord_flip() +
  scale_fill_manual(
    values = c("hydrogen bond" = MECH, "hydrophobic contact" = "#6A8EAE",
               "close contact" = "#BBBBBB"),
    breaks = c("hydrogen bond", "hydrophobic contact", "close contact"),
    name = NULL
  ) +
  labs(x = NULL, y = "Contact count", title = "Predicted Navitoclax-LAMB1 contacts",
       subtitle = "PLIP-style contacts from the static docking pose") + theme_nc() +
  theme(axis.text.y = element_text(size = 5), legend.position = "top", legend.text = element_text(size = 4.4))

## Navitoclax-LAMB1 docked-complex overview and binding-site close-up.
## The PyMOL render is raster; title and panel label remain vector objects.
if (!file.exists(DOCK_COMPLEX_FILE)) {
  stop("Missing docked-complex render: ", DOCK_COMPLEX_FILE, call. = FALSE)
}
dock_complex_img <- png::readPNG(DOCK_COMPLEX_FILE)
# The original PyMOL render uses a near-white cyan receptor. Selectively deepen
# cyan structural pixels while preserving the white canvas, green ligand,
# magenta inset and black residue labels.
rr <- dock_complex_img[, , 1]
gg <- dock_complex_img[, , 2]
bb <- dock_complex_img[, , 3]
mean_rgb <- (rr + gg + bb) / 3
cyan_chroma <- pmax(0, (gg + bb) / 2 - rr)
cyan_mask <- cyan_chroma > 0.025 & gg > rr & bb > rr
cyan_alpha <- pmin(0.90, pmax(0, cyan_chroma * 4.0 + (1 - mean_rgb) * 0.45))
cyan_target <- c(0.00, 0.42, 0.48)
for (channel in seq_len(3L)) {
  values <- dock_complex_img[, , channel]
  values[cyan_mask] <- values[cyan_mask] * (1 - cyan_alpha[cyan_mask]) +
    cyan_target[channel] * cyan_alpha[cyan_mask]
  dock_complex_img[, , channel] <- values
}
white_canvas <- rr > 0.975 & gg > 0.975 & bb > 0.975
for (channel in seq_len(3L)) dock_complex_img[, , channel][white_canvas] <- 1
p_complex <- ggplot() +
  annotation_custom(
    rasterGrob(dock_complex_img, interpolate = TRUE),
    xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf
  ) +
  coord_fixed(ratio = nrow(dock_complex_img) / ncol(dock_complex_img), expand = FALSE) +
  labs(title = "Navitoclax-LAMB1 docked complex") +
  theme_void(base_family = "Arial") +
  theme(
    plot.title = element_text(size = 7.5, face = "plain", hjust = 0),
    plot.margin = margin(3, 3, 3, 3)
  )

## i-l — 100-ns MD trajectory metrics
md_panel <- function(col, ttl, ylab, col_hex) {
  y <- md[[col]]
  md_plot <- data.table::copy(md)
  md_plot[, rolling_mean := vapply(
    seq_along(y),
    function(i) mean(y[max(1L, i - 39L):i], na.rm = TRUE),
    numeric(1)
  )]
  ggplot(md_plot, aes(time_ns, .data[[col]])) +
    geom_line(colour = scales::alpha(col_hex, .55), linewidth = .32) +
    geom_line(aes(y = rolling_mean), colour = col_hex, linewidth = .82) +
    scale_x_continuous(expand = expansion(mult = c(.03, .15))) +
    labs(x = "Time (ns)", y = ylab, title = ttl) + theme_nc()
}
p_i <- md_panel("protein_CA_RMSD_A", "Protein Cα RMSD", "RMSD (Å)", MECH)
p_j <- md_panel("ligand_RMSD_A", "Ligand RMSD", "RMSD (Å)", "#E07B5A")

## Compact MD panel: retain both raw trajectories and their rolling means,
## while presenting protein and ligand RMSD as two facets under one letter.
md_rmsd <- rbindlist(list(
  data.table(time_ns = md$time_ns, value = md$protein_CA_RMSD_A,
             metric = "Protein Cα RMSD", colour_key = "Protein"),
  data.table(time_ns = md$time_ns, value = md$ligand_RMSD_A,
             metric = "Ligand RMSD", colour_key = "Ligand")
))
md_rmsd[, rolling_mean := vapply(
  seq_len(.N),
  function(i) {
    idx <- which(metric == metric[i])
    pos <- match(i, idx)
    mean(value[idx[max(1L, pos - 39L):pos]], na.rm = TRUE)
  },
  numeric(1)
)]
md_rmsd[, metric := factor(metric, c("Protein Cα RMSD", "Ligand RMSD"))]
p_md <- ggplot(md_rmsd, aes(time_ns, value, colour = colour_key)) +
  geom_line(alpha = .30, linewidth = .30) +
  geom_line(aes(y = rolling_mean), linewidth = .78) +
  facet_wrap(~metric, nrow = 1) +
  scale_colour_manual(values = c(Protein = MECH, Ligand = "#E07B5A"), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(.02, .03))) +
  labs(x = "Time (ns)", y = "RMSD (Å)", title = "100-ns molecular dynamics") +
  theme_nc() +
  theme(strip.background = element_blank(), strip.text = element_text(size = 6.2, face = "plain"),
        panel.spacing.x = unit(5, "mm"))
p_k <- md_panel("Rg_A", "Radius of gyration", "Rg (Å)", "#56A057")
hbond_mean <- mean(md$hbond_count, na.rm = TRUE)
p_l <- md_panel("hbond_count", "Hydrogen bonds", "Count", "#3F6FB0") +
  geom_hline(yintercept = hbond_mean, linetype = 2, colour = "#555", linewidth = .35)

## f-h — three wet-lab Navitoclax response panels. The supplied composite is
## cropped into independent panels so the main figure has one numbering system.
wetlab_panel <- function(file, xlim, ylim, mask = NULL) {
  path <- file.path(SRC, file)
  if (!file.exists(path)) stop("Missing wet-lab image: ", path, call. = FALSE)
  img <- if (grepl("\\.jpe?g$", path, ignore.case = TRUE)) readJPEG(path) else readPNG(path)
  x1 <- max(1, floor(ncol(img) * xlim[[1]]))
  x2 <- min(ncol(img), ceiling(ncol(img) * xlim[[2]]))
  y1 <- max(1, floor(nrow(img) * ylim[[1]]))
  y2 <- min(nrow(img), ceiling(nrow(img) * ylim[[2]]))
  img <- img[y1:y2, x1:x2, , drop = FALSE]
  if (!is.null(mask)) {
    mx1 <- max(1, floor(ncol(img) * mask$x[[1]]))
    mx2 <- min(ncol(img), ceiling(ncol(img) * mask$x[[2]]))
    my1 <- max(1, floor(nrow(img) * mask$y[[1]]))
    my2 <- min(nrow(img), ceiling(nrow(img) * mask$y[[2]]))
    img[my1:my2, mx1:mx2, ] <- 1
  }
  ggplot() +
    annotation_custom(rasterGrob(img, interpolate = TRUE), -Inf, Inf, -Inf, Inf) +
    coord_fixed(ratio = nrow(img) / ncol(img), expand = FALSE) +
    theme_void() +
    theme(plot.margin = margin(1.5, 1.5, 1.5, 1.5))
}

wetlab_legend <- function(groups, colours, shapes, linetypes, rows = 1, text_size = 5.2) {
  z <- data.frame(
    x = rep(c(1, 2), length(groups)),
    y = rep(seq_along(groups), each = 2),
    group = factor(rep(groups, each = 2), levels = groups)
  )
  cowplot::get_legend(
    ggplot(z, aes(x, y, group = group, colour = group, shape = group, linetype = group)) +
      geom_line(linewidth = .45) + geom_point(size = 1.6) +
      scale_colour_manual(values = colours, name = NULL) +
      scale_shape_manual(values = shapes, name = NULL) +
      scale_linetype_manual(values = linetypes, name = NULL) +
      guides(colour = guide_legend(nrow = rows, byrow = TRUE),
             shape = guide_legend(nrow = rows, byrow = TRUE),
             linetype = guide_legend(nrow = rows, byrow = TRUE)) +
      theme_void() +
      theme(legend.position = "bottom", legend.text = element_text(size = text_size, face = "bold"),
            legend.key.width = unit(4.5, "mm"), legend.key.height = unit(3.2, "mm"),
            legend.spacing.x = unit(1.2, "mm"), legend.margin = margin(0, 0, 0, 0))
  )
}

wet_f_plot <- wetlab_panel(WETLAB_FILE, c(0.040, 0.340), c(0.120, 0.740))
legend_f <- wetlab_legend(
  c("Control", "1uM", "5uM", "2.5uM", "10uM"),
  rep("#333333", 5), c(16, 25, 21, 18, 22), c(1, 1, 2, 1, 2), rows = 2
)
p_f <- ggdraw() +
  draw_plot(wet_f_plot, x = .075, y = .235, width = .925, height = .70) +
  draw_grob(legend_f, x = .10, y = .015, width = .86, height = .19) +
  draw_label("Relative cell viability (% of control)", x = .018, y = .58, angle = 90,
             size = 5.7, fontfamily = "Helvetica", fontface = "bold") +
  draw_label("24", x = .247, y = .247, size = 4.8, fontfamily = "Helvetica") +
  draw_label("48", x = .517, y = .247, size = 4.8, fontfamily = "Helvetica") +
  draw_label("72", x = .786, y = .247, size = 4.8, fontfamily = "Helvetica") +
  draw_label("Time (h)", x = .56, y = .215, size = 5.2, fontfamily = "Helvetica") +
  draw_label("Navitoclax (selected concentrations)", x = .56, y = .80, size = 5.2,
             fontfamily = "Helvetica", fontface = "bold")

wet_g_plot <- wetlab_panel(
  WETLAB_FILE, c(0.365, 0.705), c(0.120, 0.740),
  mask = list(x = c(0.72, 1.00), y = c(0.84, 1.00))
)
legend_g <- wetlab_legend(
  c("Control", "si-LAMB1", "Navitoclax", "Navitoclax + si-LAMB1"),
  c("#5555FF", "#FDB66C", "#8EF39A", "#FF7D7D"), c(16, 17, 15, 25), rep(1, 4),
  rows = 2, text_size = 4.7
)
p_g <- ggdraw() +
  draw_plot(wet_g_plot, x = .070, y = .235, width = .930, height = .70) +
  draw_grob(legend_g, x = .07, y = .015, width = .91, height = .19) +
  draw_label("Relative cell viability (% of control)", x = .018, y = .58, angle = 90,
             size = 5.5, fontfamily = "Helvetica", fontface = "bold") +
  draw_label("24", x = .247, y = .247, size = 4.8, fontfamily = "Helvetica") +
  draw_label("48", x = .517, y = .247, size = 4.8, fontfamily = "Helvetica") +
  draw_label("72", x = .786, y = .247, size = 4.8, fontfamily = "Helvetica") +
  draw_label("Time (h)", x = .55, y = .215, size = 5.2, fontfamily = "Helvetica") +
  draw_label(expression(italic(LAMB1) * "-dependent Navitoclax response"),
             x = .53, y = .90, size = 5.2, fontfamily = "Helvetica")

wet_h_plot <- wetlab_panel(WETLAB_FILE, c(0.775, 0.985), c(0.120, 0.690))
p_h <- ggdraw() +
  draw_plot(wet_h_plot, x = .105, y = .255, width = .895, height = .67) +
  draw_label(expression(italic(LAMB1) ~ "loss enhances Navitoclax sensitivity"),
             x = .53, y = .975, size = 5.2, fontfamily = "Helvetica") +
  draw_label("Relative cell viability (% of control, 72 h)", x = .035, y = .58, angle = 90,
             size = 5.1, fontfamily = "Helvetica", fontface = "bold") +
  draw_label("Control", x = .29, y = .145, angle = 31, size = 4.6, fontface = "bold") +
  draw_label("Navitoclax", x = .47, y = .130, angle = 31, size = 4.6, fontface = "bold") +
  draw_label("si-LAMB1", x = .65, y = .130, angle = 31, size = 4.6, fontface = "bold") +
  draw_label("Navitoclax + si-LAMB1", x = .82, y = .105, angle = 31, size = 3.8, fontface = "bold") +
  draw_label(expression(italic(LAMB1) ~ "KD × Navitoclax interaction"),
             x = .31, y = .91, hjust = 0, size = 4.2, fontfamily = "Helvetica") +
  draw_label("Two-way ANOVA, P = 0.0055", x = .31, y = .855,
             hjust = 0, size = 4.0, fontfamily = "Helvetica") +
  draw_line(x = c(.47, .82), y = c(.73, .73), size = .32) +
  draw_label("**", x = .645, y = .748, size = 4.7) +
  draw_line(x = c(.65, .82), y = c(.64, .64), size = .32) +
  draw_label("**", x = .735, y = .658, size = 4.7)

## The two brackets compare each single treatment with the combination group.
## The interaction P value is from the two-way ANOVA reported by the experimental team.

## Reproduce the exact panel geometry of the supplied Fig8.pptx. PowerPoint
## stores this custom portrait canvas as 4,813,300 x 5,454,650 EMU.
ppt_w <- 4813300
ppt_h <- 5454650
ppt_font_scale <- (183 / 25.4) / (ppt_w / 914400)
ppt_slots <- data.table::data.table(
  letter = letters[1:12],
  x = c(-84663, 1612756, 2961514, 1, 2597166, 63064, 1613995, 3420239,
        8895, 1149665, 2299926, 3511429),
  y = c(237588, 223336, 203452, 1677541, 1624607, 2896152, 2890846, 2908321,
        4307267, 4315814, 4317792, 4315368),
  cx = c(1840366, 1335003, 1815066, 2608901, 2040112, 1467162, 1730385,
         1098618, 1239519, 1226086, 1338813, 1277840),
  cy = c(1378424, 1422578, 1398065, 1181264, 1276055, 1298746, 1317705,
         1405768, 1127298, 1116000, 1152382, 1152000)
)
ppt_slots[letter == "a", `:=`(x = 65000, cx = 1840366)]

## Absolute text-box positions extracted from the supplied Fig8.pptx.
## Do not edit these base coordinates. Use USER_LAYOUT below.
ppt_text_positions <- data.table::data.table(
  letter = letters[1:12],
  title = c(
    "Differential predicted drug sensitivity",
    "Navitoclax sensitivity by risk",
    "Exploratory GraphBAN ranking",
    "Molecular docking matrix",
    "Predicted Navitoclax-LAMB1 contacts",
    "Navitoclax response at selected doses",
    "LAMB1-dependent response to Navitoclax",
    "72-h cell viability",
    "Protein C-alpha RMSD",
    "Ligand RMSD",
    "Radius of gyration",
    "Hydrogen bonds"
  ),
  subtitle = c(
    "Representative drugs with BH FDR < 0.05",
    "Wilcoxon P = 9.4e-09; BH FDR = 3e-08; n = 152/152",
    NA_character_,
    "More negative energy indicates stronger predicted affinity",
    "PLIP-style contacts from the static docking pose",
    rep(NA_character_, 7)
  ),
  tag_x = c(125347, 1612756, 3030447, 117732, 2694010, 63064,
            1613995, 3420239, 24203.49, 1170651.66, 2327510.87, 3515957.57),
  tag_y = c(237588, 223336, 203452, 1677541, 1624607, 2896152,
            2890846, 2924988, 4307267, 4315814, 4317792, 4315368),
  title_x = c(370387, 1831059, 3574821, 656966, 3030448, 294443,
              1697636, 3722569, 273188.77, 1454593.79, 2586208.89, 3780170.76),
  title_y = c(264495, 294397, 330398, 1791220, 1692386, 2971695,
              2979186, 2971435, 4363375, 4354584, 4359270, 4362812),
  subtitle_x = c(326661, 1838702, NA, 485492, 3055721, rep(NA, 7)),
  subtitle_y = c(388343, 452149, NA, 1897914, 1828664, rep(NA, 7)),
  tag_size = c(7, 7, 7, rep(6.75, 9)),
  title_size = c(5.63, 5.63, 5.63, rep(6, 9)),
  subtitle_size = c(4, 3, NA, 4, 3, rep(NA, 7))
)

## ========================================================================
## USER EDIT BLOCK: adjust every panel, letter and title here only
## ========================================================================
## All position offsets are in millimetres.
## Horizontal: negative = left, positive = right.
## Vertical:   negative = up,   positive = down.
## Scale: 1.00 = original size; 0.90 = 10% smaller; 1.10 = 10% larger.
##
## panel_x/panel_y move the complete panel and its text, in mm.
## panel_w/panel_h scale the panel width and height; 1 means unchanged.
## letter_x/letter_y, title_x/title_y and subtitle_x/subtitle_y are additional
## text-only offsets in mm. Negative x = left; negative y = up.
layout_row <- function(letter, panel_x = 0, panel_y = 0, panel_w = 1, panel_h = 1,
                       letter_x = 0, letter_y = 0,
                       title_x = 0, title_y = 0,
                       subtitle_x = 0, subtitle_y = 0,
                       letter_size = 1, title_size = 1, subtitle_size = 1) {
  data.table::data.table(
    letter = letter,
    panel_dx_mm = panel_x, panel_dy_mm = panel_y,
    panel_w_scale = panel_w, panel_h_scale = panel_h,
    tag_dx_mm = letter_x, tag_dy_mm = letter_y,
    title_dx_mm = title_x, title_dy_mm = title_y,
    subtitle_dx_mm = subtitle_x, subtitle_dy_mm = subtitle_y,
    tag_scale = letter_size, title_scale = title_size,
    subtitle_scale = subtitle_size
  )
}

USER_LAYOUT <- data.table::rbindlist(list(
  ## PANEL a
  layout_row("a", panel_x = 0, panel_y = 0, panel_w = 1, panel_h = 1,
             letter_x = 0, letter_y = 0, title_x = 0, title_y = 0,
             subtitle_x = 4, subtitle_y = 0),
  ## PANEL b
  layout_row("b", panel_x = 0, panel_y = 0, panel_w = 1, panel_h = 1,
             letter_x = 1, letter_y = 0, title_x = 0, title_y = -1,
             subtitle_x = 0, subtitle_y = -2),
  ## PANEL c
  layout_row("c", panel_x = 0, panel_y = 0, panel_w = 1, panel_h = 1,
             letter_x = 7, letter_y = 0, title_x = 0, title_y =-2),
  ## PANEL d
  layout_row("d", panel_x = 0, panel_y = 0, panel_w = 1, panel_h = 1,
             letter_x = 3, letter_y = 0, title_x = 0, title_y = -3, 
             subtitle_x = 0, subtitle_y = -3),
  ## PANEL e
  layout_row("e", panel_x = 0, panel_y = 0, panel_w = 1, panel_h = 1,
             letter_x = 4, letter_y = 0, title_x = 0, title_y = 0,
             subtitle_x = 0, subtitle_y = -1),
  ## PANEL f
  layout_row("f", panel_x = 0, panel_y = 0, panel_w = 1, panel_h = 1,
             letter_x = 0, letter_y = 0, title_x = 0, title_y = 0),
  ## PANEL g
  layout_row("g", panel_x = 0, panel_y = 0, panel_w = 1, panel_h = 1,
             letter_x = 0, letter_y = 1, title_x = 0, title_y = 0),
  ## PANEL h
  layout_row("h", panel_x = 0, panel_y = 0, panel_w = 1, panel_h = 1,
             letter_x = 0, letter_y = 0, title_x = 0, title_y = 0),
  ## PANEL i
  layout_row("i", panel_x = 0, panel_y = 0, panel_w = 1, panel_h = 1,
             letter_x = 0, letter_y = 0, title_x = 0, title_y = 0),
  ## PANEL j
  layout_row("j", panel_x = 0, panel_y = 0, panel_w = 1, panel_h = 1,
             letter_x = 0, letter_y = 0, title_x = 0, title_y = 0),
  ## PANEL k
  layout_row("k", panel_x = 0, panel_y = 0, panel_w = 1, panel_h = 1,
             letter_x = 0, letter_y = 0, title_x = 0, title_y = 0),
  ## PANEL l
  layout_row("l", panel_x = 0, panel_y = 0, panel_w = 1, panel_h = 1,
             letter_x = 0, letter_y = 0, title_x = 0, title_y = 0)
))

MM_TO_EMU <- 36000
ppt_slots[USER_LAYOUT, on = "letter", `:=`(
  x = x + i.panel_dx_mm * MM_TO_EMU,
  y = y + i.panel_dy_mm * MM_TO_EMU,
  cx = cx * i.panel_w_scale,
  cy = cy * i.panel_h_scale
)]
ppt_text_positions[USER_LAYOUT, on = "letter", `:=`(
  tag_x = tag_x + (i.panel_dx_mm + i.tag_dx_mm) * MM_TO_EMU,
  tag_y = tag_y + (i.panel_dy_mm + i.tag_dy_mm) * MM_TO_EMU,
  title_x = title_x + (i.panel_dx_mm + i.title_dx_mm) * MM_TO_EMU,
  title_y = title_y + (i.panel_dy_mm + i.title_dy_mm) * MM_TO_EMU,
  subtitle_x = subtitle_x + (i.panel_dx_mm + i.subtitle_dx_mm) * MM_TO_EMU,
  subtitle_y = subtitle_y + (i.panel_dy_mm + i.subtitle_dy_mm) * MM_TO_EMU,
  tag_size = tag_size * i.tag_scale,
  title_size = title_size * i.title_scale,
  subtitle_size = subtitle_size * i.subtitle_scale
)]

tag_panel <- function(plot, panel_letter) {
  has_subtitle <- panel_letter %in% c("a", "b", "d", "e")
  blank_labels <- if (has_subtitle) {
    labs(title = " ", subtitle = " ", tag = " ")
  } else {
    labs(title = " ", tag = " ")
  }
  plot + blank_labels +
    theme(
      plot.title = element_text(colour = "white", face = "plain"),
      plot.subtitle = element_text(colour = "white", face = "plain"),
      plot.tag = element_text(colour = "white", size = 9, face = "bold", family = "Helvetica"),
      plot.tag.position = c(0, 1.02)
    )
}

panel_list <- list(p_a, p_b, p_c, p_d, p_e, p_f, p_g, p_h, p_i, p_j, p_k, p_l)
fig <- cowplot::ggdraw()
for (idx in seq_len(nrow(ppt_slots))) {
  slot <- ppt_slots[idx]
  fig <- fig + cowplot::draw_plot(
    tag_panel(panel_list[[idx]], slot$letter),
    x = slot$x / ppt_w,
    y = 1 - (slot$y + slot$cy) / ppt_h,
    width = slot$cx / ppt_w,
    height = slot$cy / ppt_h
  )
}

## Draw panel letters and titles as independent vector text at the exact
## PowerPoint text-box coordinates. This prevents panel scaling from moving them.
for (idx in seq_len(nrow(ppt_text_positions))) {
  txt <- ppt_text_positions[idx]
  fig <- fig +
    cowplot::draw_label(
      txt$letter,
      x = txt$tag_x / ppt_w,
      y = 1 - txt$tag_y / ppt_h,
      hjust = 0,
      vjust = 1,
      fontfamily = "Helvetica",
      fontface = "bold",
      size = txt$tag_size * ppt_font_scale
    ) +
    cowplot::draw_label(
      txt$title,
      x = txt$title_x / ppt_w,
      y = 1 - txt$title_y / ppt_h,
      hjust = 0,
      vjust = 1,
      fontfamily = "Helvetica",
      fontface = "plain",
      size = txt$title_size * ppt_font_scale
    )
  if (!is.na(txt$subtitle)) {
    fig <- fig + cowplot::draw_label(
      txt$subtitle,
      x = txt$subtitle_x / ppt_w,
      y = 1 - txt$subtitle_y / ppt_h,
      hjust = 0,
      vjust = 1,
      fontfamily = "Helvetica",
      fontface = "plain",
      size = txt$subtitle_size * ppt_font_scale
    )
  }
}
fig <- fig + cowplot::draw_label(
  "Figure 8",
  x = 0.01,
  y = 0.992,
  hjust = 0,
  vjust = 1,
  fontfamily = "Helvetica",
  fontface = "bold",
  size = 18
)

save_pdf_quartz <- function(plot, path, width, height) {
  grDevices::quartz(file = path, type = "pdf", width = width, height = height,
                    family = "Arial")
  print(plot)
  dev.off()
}

save_panel <- function(plot, letter, width, height) {
  png_path <- file.path(PANEL_OUT, paste0(letter, ".png"))
  svg_path <- file.path(PANEL_OUT, paste0(letter, ".svg"))
  pdf_path <- file.path(PANEL_OUT, paste0(letter, ".pdf"))
  ggsave(png_path, plot, width = width, height = height, dpi = 450,
         bg = "white", device = ragg::agg_png)
  svglite::svglite(svg_path, width = width, height = height)
  print(plot)
  dev.off()
  save_pdf_quartz(plot, pdf_path, width, height)
}

## Override the legacy PowerPoint geometry with the final evidence sequence.
## Main panels: sensitivity -> docking -> compact MD -> functional response.
middle_row <- (p_complex | p_md) +
  plot_layout(widths = c(1.08, 1.92))
fig <- (p_a | p_b | p_d) /
       middle_row /
       (p_f | p_g | p_h) +
  plot_layout(heights = c(1.0, .92, 1.05)) +
  plot_annotation(title = "Figure 8", tag_levels = "a") &
  theme(plot.tag = element_text(size = 9, face = "bold", family = "Helvetica"))

main_panels <- list(a = p_a, b = p_b, c = p_d, d = p_complex, e = p_i,
                    f = p_f, g = p_g, h = p_h)
main_panels$e <- p_md
for (letter in names(main_panels)) {
  panel_width <- if (letter == "e") 7.2 else 4.6
  save_panel(main_panels[[letter]], letter, panel_width, 3.7)
}

MOVED <- file.path(PACKAGE, "supplementary_figures", "panels_moved_from_main")
dir.create(MOVED, showWarnings = FALSE, recursive = TRUE)
moved_panels <- list(GraphBAN = p_c, predicted_contacts = p_e,
                     radius_of_gyration = p_k, hydrogen_bonds = p_l)
for (nm in names(moved_panels)) {
  ggsave(file.path(MOVED, paste0("Fig8_", nm, ".png")), moved_panels[[nm]],
         width = 4.4, height = 3.5, dpi = 600, device = ragg::agg_png)
  ggsave(file.path(MOVED, paste0("Fig8_", nm, ".svg")), moved_panels[[nm]], width = 4.4, height = 3.5, device = svglite::svglite)
  save_pdf_quartz(moved_panels[[nm]], file.path(MOVED, paste0("Fig8_", nm, ".pdf")),
                  4.4, 3.5)
}

w <- 183 / 25.4
h <- 170 / 25.4
ggsave(file.path(OUT, "Figure8.png"), fig, width = w, height = h, dpi = 400,
       bg = "white", device = ragg::agg_png)
tryCatch({ svglite::svglite(file.path(OUT, "Figure8.svg"), width = w, height = h); print(fig); dev.off() },
         error = function(e) message("svg skipped: ", conditionMessage(e)))
tryCatch({ save_pdf_quartz(fig, file.path(OUT, "Figure8.pdf"), w, h) },
         error = function(e) message("pdf skipped: ", conditionMessage(e)))
cat("wrote Figure8.{png,svg,pdf} and main panels a-h PNG/PDF/SVG | docking drugs:",
    uniqueN(dock$drug),
    "| note: f-h preserve the supplied raster data layer with vector labels/annotations\n")
