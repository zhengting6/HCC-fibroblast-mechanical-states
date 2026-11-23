#!/usr/bin/env Rscript
# Figure 3f redraw: COLLAGEN (0.04) flattened every other pathway on a linear scale;
# senders were in alphabetical order with raw column names (Fibroblast_HMS, T_NK);
# and sender-pathway pairs with no interaction were left blank instead of zero.
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr); library(scales)
})
root <- Sys.getenv("LIHC_ROOT", ".")
proj <- file.path(root, "figures")
source(file.path(proj, "code_main_figures/style.R")); theme_set(theme_nc())
out <- file.path(proj, "main_figures/enrichment_panels")

raw <- read_tsv(Sys.glob(file.path(root,
  "results/block06_*/data/block06_cellchat_pathway_interactions.tsv"))[[1]],
  show_col_types = FALSE)
flow <- raw %>% group_by(pathway_name, source) %>%
  summarise(flow = sum(prob), .groups = "drop")
top <- flow %>% group_by(pathway_name) %>% summarise(total = sum(flow), .groups = "drop") %>%
  slice_max(total, n = 12)
send_lv <- c("Fibroblast_LMS", "Fibroblast_MMS", "Fibroblast_HMS",
             "Endothelial", "Myeloid", "T_NK", "B", "Hepatocyte")
send_lab <- c("LMS", "MMS", "HMS", "Endothelial", "Myeloid", "T/NK", "B", "Hepatocyte")
d <- flow %>% filter(pathway_name %in% top$pathway_name) %>%
  complete(pathway_name, source, fill = list(flow = 0)) %>%   # absent pair = no signal, not missing
  filter(source %in% send_lv) %>%
  left_join(top, by = "pathway_name") %>%
  mutate(source = factor(source, send_lv, send_lab),
         pathway_name = reorder(pathway_name, total))
stopifnot(nrow(d) == length(unique(d$pathway_name)) * length(send_lv))

p <- ggplot(d, aes(source, pathway_name, fill = flow)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  annotate("segment", x = 3.5, xend = 3.5,
           y = 0.5, yend = length(unique(d$pathway_name)) + 0.5,
           colour = NC$ink, linewidth = 0.45) +
  scale_fill_gradientn(colours = c("#FFFFFF", "#F6D9D2", "#DE9389", "#B8343B", "#7A1220"),
                       trans = "sqrt", name = "Information flow\n(summed probability)",
                       breaks = c(0, 0.005, 0.02, 0.04)) +
  labs(x = "Sender", y = NULL,
       caption = "Square-root colour scale; COLLAGEN would otherwise flatten every other pathway. Fibroblast states are left of the rule.") +
  theme_nc(6.2) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1),
        axis.line = element_blank(), axis.ticks = element_blank(),
        legend.key.height = unit(6, "mm"),
        plot.caption = element_text(size = 4.6, colour = "#666666", hjust = 0))
save_pub_r(p, file.path(out, "Figure3f_CellChat_pathway_information_flow"), 130, 92)
cat("pathways:", length(unique(d$pathway_name)), " senders:", nlevels(d$source), "\n")
