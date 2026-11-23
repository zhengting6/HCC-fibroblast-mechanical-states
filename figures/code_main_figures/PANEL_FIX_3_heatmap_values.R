#!/usr/bin/env Rscript

# Add cell values to Figure 3a, 3b and 3f without changing their data or scale.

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
theme_set(theme_nc())
out_main <- file.path(proj, "main_figures/enrichment_panels")
out_supp <- file.path(proj, "supplementary_figures/enrichment_panels")

one <- function(pattern) Sys.glob(file.path(root, pattern))[[1]]
grp <- c("B", "Endothelial", "Fibroblast_HMS", "Fibroblast_LMS",
         "Fibroblast_MMS", "Hepatocyte", "Myeloid", "T_NK")
grp_lab <- c("B", "Endothelial", "HMS", "LMS", "MMS",
             "Hepatocyte", "Myeloid", "T/NK")

# the leading zero stays: Nature's style asks for 0.0018, not .0018
fmt_weight <- function(x) ifelse(x == 0, "0", sprintf("%.4f", x))
fmt_prob <- function(x) ifelse(x == 0, "0", sprintf("%.3f", x))

## Figure 3a: aggregate CellChat sender-receiver weights.
wt <- read_tsv(one(
  "results/block06_*/data/block06_cellchat_net_weight_matrix_long.tsv"
), show_col_types = FALSE) %>%
  filter(source %in% grp, target %in% grp) %>%
  mutate(source = factor(source, grp, grp_lab),
         target = factor(target, grp, grp_lab),
         label = fmt_weight(weight),
         text_colour = ifelse(rescale(weight) < 0.58, "white", "#222222"))

p_a <- ggplot(wt, aes(target, source, fill = weight)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  geom_text(aes(label = label, colour = text_colour), size = 1.45) +
  scale_colour_identity() +
  scale_fill_viridis_c(option = "magma", name = "Communication\nweight") +
  labs(x = "Receiver", y = "Sender") +
  theme_nc(6.2) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1),
        axis.line = element_blank(), axis.ticks = element_blank())
save_pub_r(p_a, file.path(out_supp, "Figure3a_communication_strength_vector"),
           120, 90)

## Figure 3b: outgoing pathway probability by fibroblast state.
op <- read_tsv(one(
  "results/block06_*/data/block06_fibroblast_state_outgoing_pathways.tsv"
), show_col_types = FALSE) %>%
  filter(grepl("^Fibroblast_", source)) %>%
  mutate(state = factor(sub("Fibroblast_", "", source), c("LMS", "MMS", "HMS")))
top12 <- op %>% group_by(pathway_name) %>%
  summarise(total = sum(outgoing_prob), .groups = "drop") %>%
  slice_max(total, n = 12)
ecm <- c("COLLAGEN", "FN1", "LAMININ", "THBS")
d_b <- op %>% filter(pathway_name %in% top12$pathway_name) %>%
  complete(state, pathway_name, fill = list(outgoing_prob = 0)) %>%
  left_join(top12, by = "pathway_name") %>%
  mutate(pathway_name = reorder(pathway_name, -total),
         label = fmt_prob(outgoing_prob),
         text_colour = ifelse(outgoing_prob >= 0.010, "white", "#222222"))

p_b <- ggplot(d_b, aes(pathway_name, state, fill = outgoing_prob)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = label, colour = text_colour), size = 1.4) +
  scale_colour_identity() +
  scale_fill_gradientn(colours = c("#FFFFFF", "#F6D9D2", "#DE9389", "#B8343B", "#7A1220"),
                       trans = "sqrt", name = "Outgoing communication probability",
                       breaks = c(0, 0.002, 0.01, 0.025)) +
  labs(x = NULL, y = NULL,
       caption = "Square-root colour scale; ECM-associated pathways are shown in red type.") +
  theme_nc(6.4) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1,
                                   colour = ifelse(levels(d_b$pathway_name) %in% ecm,
                                                   NC$HMS, NC$ink),
                                   face = ifelse(levels(d_b$pathway_name) %in% ecm,
                                                "bold", "plain")),
        axis.line = element_blank(), axis.ticks = element_blank(),
        legend.key.width = grid::unit(14, "mm"), legend.position = "bottom",
        plot.caption = element_text(size = 4.4, colour = "#666666", hjust = 0))
# Superseded: PANEL_FIX_DRAWING.R writes this panel and runs after this script in
# build_all.py's sorted order, so this call only ever produced a file that was
# immediately overwritten - except when a script is rerun on its own, which is
# how Figure 1n came back as the wrong drawing on 14 Nov.
# save_pub_r(p_b, file.path(out_main, "Figure3b_outgoing_pathways_sqrt"),
#            130, 62)
# 
## Figure 3f: pathway information flow across all sender groups.
raw <- read_tsv(one(
  "results/block06_*/data/block06_cellchat_pathway_interactions.tsv"
), show_col_types = FALSE)
flow <- raw %>% group_by(pathway_name, source) %>%
  summarise(flow = sum(prob), .groups = "drop")
top <- flow %>% group_by(pathway_name) %>%
  summarise(total = sum(flow), .groups = "drop") %>% slice_max(total, n = 12)
send_lv <- c("Fibroblast_LMS", "Fibroblast_MMS", "Fibroblast_HMS",
             "Endothelial", "Myeloid", "T_NK", "B", "Hepatocyte")
send_lab <- c("LMS", "MMS", "HMS", "Endothelial", "Myeloid", "T/NK", "B", "Hepatocyte")
d_f <- flow %>% filter(pathway_name %in% top$pathway_name) %>%
  complete(pathway_name, source, fill = list(flow = 0)) %>%
  filter(source %in% send_lv) %>% left_join(top, by = "pathway_name") %>%
  mutate(source = factor(source, send_lv, send_lab),
         pathway_name = reorder(pathway_name, total),
         label = fmt_prob(flow),
         text_colour = ifelse(flow >= 0.013, "white", "#222222"))

p_f <- ggplot(d_f, aes(source, pathway_name, fill = flow)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = label, colour = text_colour), size = 1.35) +
  scale_colour_identity() +
  annotate("segment", x = 3.5, xend = 3.5, y = 0.5,
           yend = length(unique(d_f$pathway_name)) + 0.5,
           colour = NC$ink, linewidth = 0.45) +
  scale_fill_gradientn(colours = c("#FFFFFF", "#F6D9D2", "#DE9389", "#B8343B", "#7A1220"),
                       trans = "sqrt", name = "Information flow\n(summed probability)",
                       breaks = c(0, 0.005, 0.02, 0.04)) +
  labs(x = "Sender", y = NULL,
       caption = "Square-root colour scale; fibroblast states are left of the rule.") +
  theme_nc(6.2) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1),
        axis.line = element_blank(), axis.ticks = element_blank(),
        legend.key.height = grid::unit(6, "mm"),
        plot.caption = element_text(size = 4.6, colour = "#666666", hjust = 0))
# Superseded: PANEL_FIX_3f.R writes this panel and runs after this script in
# build_all.py's sorted order, so this call only ever produced a file that was
# immediately overwritten - except when a script is rerun on its own, which is
# how Figure 1n came back as the wrong drawing on 14 Nov.
# save_pub_r(p_f, file.path(out_main, "Figure3f_CellChat_pathway_information_flow"),
#            130, 92)
# 
