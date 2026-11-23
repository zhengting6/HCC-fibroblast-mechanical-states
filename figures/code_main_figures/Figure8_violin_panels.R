#!/usr/bin/env Rscript
# Figure 8b, d and g: violin + boxplot + raw-data overlays.
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(data.table)
})

root <- Sys.getenv("LIHC_ROOT", ".")
proj <- file.path(root, "figures")
source(file.path(proj, "code_main_figures/style.R"))
theme_set(theme_nc())
one <- function(pattern) Sys.glob(file.path(root, pattern))[[1]]

main_edit <- file.path(proj, "main_figures/editable_svg_panels/Figure8")
main_new <- file.path(proj, "main_figures/enrichment_panels")
dir.create(main_edit, recursive = TRUE, showWarnings = FALSE)
dir.create(main_new, recursive = TRUE, showWarnings = FALSE)

high_col <- "#C56F5B"
low_col <- "#4F9A98"
gene_cols <- c(VEGFA = "#79A96B", LAMB1 = "#6A8EAE",
               RAC1 = "#C58A55", PLOD1 = "#A47FA6")
contact_cols <- c(`close contact` = "#A9A9A9",
                  `hydrophobic contact` = "#6A8EAE",
                  `hydrogen bond` = high_col)

theme_reference_violin <- function(base = 6.2) {
  theme_minimal(base_size = base, base_family = "Helvetica") +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      panel.grid.major.y = element_line(colour = "#CFCFCF", linewidth = 0.28,
                                        linetype = "dashed"),
      panel.grid.minor.y = element_blank(),
      axis.line = element_line(colour = "#333333", linewidth = 0.32),
      axis.ticks = element_line(colour = "#333333", linewidth = 0.28),
      axis.text = element_text(colour = "#222222"),
      strip.background = element_rect(fill = "#E3F0DF", colour = NA),
      strip.text = element_text(size = base, face = "bold", colour = "#222222",
                                margin = margin(1.2, 1, 1.2, 1)),
      plot.margin = margin(2, 2, 1.5, 2)
    )
}

## b: predicted Navitoclax sensitivity by risk group
pred <- fread(one("results/block24_*/data/block24_drug_predictions_by_sample.tsv"))
clin <- fread(one("results/block18_*/data/block18_tcga_survival_clinical_with_scaled_risk.tsv"))
drug_stats <- fread(one("results/block24_*/data/block24_differential_drugs_p_lt_0.05.tsv"))
nav <- merge(pred[, .(sample_id, Navitoclax = Navitoclax_1011)],
             clin[, .(sample_id, risk_group)], by = "sample_id") %>%
  mutate(risk_group = factor(risk_group, c("High", "Low")),
         panel = "Navitoclax sensitivity by risk")
nav_stat <- drug_stats[drug == "Navitoclax_1011"][1]
nav_n <- nav %>% count(risk_group) %>%
  mutate(label = paste0(risk_group, "\n(n = ", n, ")"))
nav_labels <- setNames(nav_n$label, nav_n$risk_group)
label_y <- max(nav$Navitoclax, na.rm = TRUE) * 1.075

p_b <- ggplot(nav, aes(risk_group, Navitoclax, fill = risk_group, colour = risk_group)) +
  geom_violin(width = 0.72, trim = TRUE, alpha = 0.58, linewidth = 0.38) +
  geom_boxplot(width = 0.14, outlier.shape = NA, alpha = 0.76,
               colour = "#333333", linewidth = 0.32) +
  geom_jitter(width = 0.075, height = 0, size = 0.55, alpha = 0.34,
              show.legend = FALSE) +
  annotate("text", x = 1.5, y = label_y,
           label = sprintf("P = %.2g", nav_stat$p_value), size = 2.05,
           fontface = "italic") +
  scale_fill_manual(values = c(High = "#EE8C8C", Low = "#8E99EA"), guide = "none") +
  scale_colour_manual(values = c(High = "#D45C5C", Low = "#5967D8"), guide = "none") +
  scale_x_discrete(labels = nav_labels) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
  facet_wrap(~panel) +
  labs(x = NULL, y = "Predicted IC50 (Navitoclax)") +
  theme_reference_violin(6.2) +
  theme(axis.text.x = element_text(size = 5.1, lineheight = 0.88))
save_pub_r(p_b, file.path(main_edit, "b"), 82, 66)

## d: GraphBAN scores by target gene
gb <- fread(one("results/block25_*/data/block25_graphban_all_pairs_with_score.tsv")) %>%
  filter(gene %in% names(gene_cols)) %>%
  mutate(gene = factor(gene, names(gene_cols)),
         panel = "GraphBAN scores by target")
gb_n <- gb %>% count(gene) %>% mutate(label = paste0(gene, "\n(n = ", n, ")"))
gb_labels <- setNames(gb_n$label, gb_n$gene)

p_d <- ggplot(gb, aes(gene, GraphBAN_score, fill = gene, colour = gene)) +
  geom_violin(width = 0.72, trim = TRUE, alpha = 0.58, linewidth = 0.36) +
  geom_boxplot(width = 0.13, outlier.shape = NA, alpha = 0.76,
               colour = "#333333", linewidth = 0.30) +
  geom_jitter(width = 0.065, height = 0, size = 0.42, alpha = 0.24,
              show.legend = FALSE) +
  scale_fill_manual(values = gene_cols, guide = "none") +
  scale_colour_manual(values = gene_cols, guide = "none") +
  scale_x_discrete(labels = gb_labels) +
  facet_wrap(~panel) +
  labs(x = NULL, y = "GraphBAN score") +
  theme_reference_violin(5.9) +
  theme(axis.text.x = element_text(size = 4.5, face = "italic", lineheight = 0.86))
save_pub_r(p_d, file.path(main_new, "Figure8d_GraphBAN_violin"), 66, 64)

## g: predicted contact distances. A density cannot be estimated for n = 1,
## so the hydrogen-bond group is represented by its observed point only.
plip <- fread(one("results/block26_*/data/block26_best_pair_plip_style_interactions.tsv")) %>%
  mutate(interaction_type = factor(interaction_type,
                                   c("close contact", "hydrophobic contact", "hydrogen bond")),
         panel = "Predicted Navitoclax-LAMB1 contacts")
plip_n <- plip %>% count(interaction_type) %>%
  mutate(label = paste0(c("Close", "Hydrophobic", "Hydrogen bond"), "\n(n = ", n, ")"))
plip_labels <- setNames(plip_n$label, plip_n$interaction_type)
plip_density <- plip %>% group_by(interaction_type) %>% filter(n() >= 2) %>% ungroup()
plip_box <- plip %>% group_by(interaction_type) %>% filter(n() >= 5) %>% ungroup()

p_g <- ggplot(plip, aes(interaction_type, distance_angstrom,
                         fill = interaction_type, colour = interaction_type)) +
  geom_violin(data = plip_density, width = 0.72, trim = TRUE,
              alpha = 0.58, linewidth = 0.38) +
  geom_boxplot(data = plip_box, width = 0.14, outlier.shape = NA,
               alpha = 0.76, colour = "#333333", linewidth = 0.32) +
  geom_jitter(width = 0.07, height = 0, size = 0.82, alpha = 0.65,
              show.legend = FALSE) +
  scale_fill_manual(values = contact_cols, guide = "none") +
  scale_colour_manual(values = contact_cols, guide = "none") +
  scale_x_discrete(labels = plip_labels) +
  facet_wrap(~panel) +
  labs(x = NULL, y = "Contact distance (Å)") +
  theme_reference_violin(6.1) +
  theme(axis.text.x = element_text(size = 4.7, lineheight = 0.86))
# Superseded: PANEL_FIX_DRAWING.R writes this panel and runs after this script in
# build_all.py's sorted order, so this call only ever produced a file that was
# immediately overwritten - except when a script is rerun on its own, which is
# how Figure 1n came back as the wrong drawing on 14 Nov.
# save_pub_r(p_g, file.path(main_new, "Figure8g_PLIP_contacts"), 90, 62)

message("Updated Figure 8b, d and g violin panels.")
