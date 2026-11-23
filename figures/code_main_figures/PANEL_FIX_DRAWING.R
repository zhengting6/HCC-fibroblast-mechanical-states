#!/usr/bin/env Rscript
# Fixes for the drawing problems found in PANEL_DRAWING_REVIEW.md.
# Each block says what was wrong with the original panel.
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr)
  library(patchwork); library(scales)
})
root <- Sys.getenv("LIHC_ROOT", ".")
proj <- file.path(root, "figures")
source(file.path(proj, "code_main_figures/style.R")); theme_set(theme_nc())
outM <- Sys.getenv("NC_MAIN_PANEL_OUT", file.path(proj, "main_figures/enrichment_panels"))
outS <- Sys.getenv("NC_SUPP_PANEL_OUT", file.path(proj, "supplementary_figures/enrichment_panels"))
dir.create(outS, recursive = TRUE, showWarnings = FALSE)
one <- function(p) Sys.glob(file.path(root, p))[[1]]
safe_p <- function(p) vapply(p, function(x) {
  if (is.na(x)) return("italic(P) == NA")
  if (x < 1e-300) return("italic(P) < 10^-300")
  p_plotmath(x)
}, character(1))
ORD <- c("LMS", "MMS", "HMS"); SC <- c(LMS = NC$LMS, MMS = NC$MMS, HMS = NC$HMS)
FIG6_HIGH <- "#C56F5B"

## Fig 3b -- linear colour scale let COLLAGEN (0.025) wash out the other 11 pathways
message("Fig 3b")
op <- read_tsv(one("results/block06_*/data/block06_fibroblast_state_outgoing_pathways.tsv"),
               show_col_types = FALSE) %>%
  filter(grepl("^Fibroblast_", source)) %>%
  mutate(state = factor(sub("Fibroblast_", "", source), ORD))
top12 <- op %>% group_by(pathway_name) %>% summarise(t = sum(outgoing_prob), .groups = "drop") %>%
  slice_max(t, n = 12)
ECM <- c("COLLAGEN", "FN1", "LAMININ", "THBS")
d3b <- op %>% filter(pathway_name %in% top12$pathway_name) %>%
  complete(state, pathway_name, fill = list(outgoing_prob = 0)) %>%
  left_join(top12, by = "pathway_name") %>%
  mutate(pathway_name = reorder(pathway_name, -t))
p3b <- ggplot(d3b, aes(pathway_name, state, fill = outgoing_prob)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  scale_fill_gradientn(colours = c("#FFFFFF", "#F6D9D2", "#DE9389", "#B8343B", "#7A1220"),
                       trans = "sqrt", name = "Outgoing communication probability",
                       breaks = c(0, 0.002, 0.01, 0.025)) +
  labs(x = NULL, y = NULL,
       caption = "Square-root colour scale: on a linear scale COLLAGEN (0.025) renders every other pathway white. ECM-associated pathways in red type.") +
  theme_nc(6.4) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1,
                                   colour = ifelse(levels(d3b$pathway_name) %in% ECM,
                                                   NC$HMS, NC$ink),
                                   face = ifelse(levels(d3b$pathway_name) %in% ECM,
                                                 "bold", "plain")),
        axis.line = element_blank(), axis.ticks = element_blank(),
        legend.key.width = unit(14, "mm"), legend.position = "bottom",
        plot.caption = element_text(size = 4.4, colour = "#666666", hjust = 0))
save_pub_r(p3b, file.path(outM, "Figure3b_outgoing_pathways_sqrt"), 130, 62)

## Fig 4f / S6c / S6d -- y axes spanning only 0.31-0.39 amplify a tiny change
message("Fig 4f, S6c, S6d")
ab <- read_tsv(one("results/block11_*/data/block11_state_abundance_along_spatial_pseudotime.tsv"),
               show_col_types = FALSE)
traj <- ab %>%
  select(sample, trajectory_bin, LMS = LMS_share_mean, MMS = MMS_share_mean, HMS = HMS_share_mean) %>%
  pivot_longer(c(LMS, MMS, HMS), names_to = "state", values_to = "share") %>%
  group_by(trajectory_bin, state) %>% summarise(share = mean(share), .groups = "drop") %>%
  mutate(state = factor(state, ORD))
rng <- range(traj$share)
p4f <- ggplot(traj, aes(trajectory_bin, share, colour = state)) +
  geom_hline(yintercept = 1/3, linetype = "22", colour = "#999999", linewidth = 0.4) +
  geom_line(linewidth = 0.8) + geom_point(size = 1.1) +
  scale_colour_manual(values = SC, name = "State") +
  scale_x_continuous(breaks = seq(2, 12, 2)) +
  scale_y_continuous(limits = c(0, 0.5), breaks = seq(0, 0.5, 0.1),
                     labels = percent_format(accuracy = 1)) +
  annotate("text", x = 12, y = 1/3, label = "equal share", hjust = 1, vjust = -0.6,
           size = 1.9, colour = "#777777") +
  labs(x = "Equal-width spatial-pseudotime bin (1-12)", y = "Mean smoothed state share",
       caption = sprintf("Axis anchored at zero. The full range of the plotted means is %.3f-%.3f, so the trend is small in absolute terms.",
                         rng[1], rng[2])) +
  theme_nc(6.4) +
  theme(legend.position = "right",
        plot.caption = element_text(size = 4.4, colour = "#666666", hjust = 0))
save_pub_r(p4f, file.path(outM, "Figure4e_state_share_along_pseudotime"), 110, 62)

site_share <- ab %>%
  mutate(site = factor(substr(sample, nchar(sample), nchar(sample)), c("N", "L", "T"),
                       c("Adjacent", "Margin", "Tumour"))) %>%
  select(sample, site, LMS = LMS_share_mean, MMS = MMS_share_mean, HMS = HMS_share_mean) %>%
  pivot_longer(c(LMS, MMS, HMS), names_to = "state", values_to = "share") %>%
  group_by(sample, site, state) %>% summarise(share = mean(share), .groups = "drop") %>%
  mutate(state = factor(state, ORD))
p6c <- ggplot(site_share, aes(site, share, colour = state)) +
  geom_hline(yintercept = 1/3, linetype = "22", colour = "#999999", linewidth = 0.4) +
  geom_line(aes(group = interaction(sample, state)), alpha = 0.35, linewidth = 0.4) +
  geom_point(size = 1.4, alpha = 0.85) +
  stat_summary(aes(group = state), fun = mean, geom = "line", linewidth = 1.1) +
  facet_wrap(~state, nrow = 1) +
  scale_colour_manual(values = SC, guide = "none") +
  scale_y_continuous(limits = c(0, 0.5), labels = percent_format(accuracy = 1)) +
  labs(x = NULL, y = "State abundance share",
       caption = "n = 4 sections per site; individual sections shown as points and thin lines, thick line is the mean. Axis anchored at zero.") +
  theme_nc(6.4) +
  theme(strip.background = element_rect(fill = NC$strip_light, colour = NA),
        plot.caption = element_text(size = 4.4, colour = "#666666", hjust = 0))
save_pub_r(p6c, file.path(outS, "SupplementaryS6c_state_share_by_site"), 130, 60)

## S1d -- -log10 JackStraw p saturates at 300 for the first ~20 PCs
message("S1d")
pv <- read_tsv(one("results/block01_*/data/block01_pca_variance.tsv"), show_col_types = FALSE)
js <- read_tsv(one("results/block01_*/data/block01_jackstraw_pc_significance.tsv"), show_col_types = FALSE)
nsig <- sum(js$p_value < 0.05, na.rm = TRUE)
p1d <- ggplot(pv %>% filter(PC <= 50), aes(PC, variance_ratio * 100)) +
  annotate("rect", xmin = 0.5, xmax = 40.5, ymin = -Inf, ymax = Inf,
           fill = "#EFEFEF", colour = NA) +
  geom_line(colour = "#8FA8BD", linewidth = 0.4) +
  geom_point(aes(colour = PC <= 40), size = 1.1) +
  geom_vline(xintercept = 40.5, linetype = "22", colour = "#777777", linewidth = 0.45) +
  annotate("text", x = 40, y = Inf, vjust = 1.6, hjust = 1.05, size = 2.0,
           label = sprintf("PCs 1-40 used downstream\n%d of %d PCs had JackStraw P < 0.05",
                           nsig, nrow(js))) +
  scale_colour_manual(values = c(`TRUE` = NC$HMS, `FALSE` = "#BBBBBB"), guide = "none") +
  labs(x = "Principal component", y = "Variance explained (%)",
       caption = "Replaces the earlier -log10 JackStraw P panel: that statistic was 0 for the leading PCs, so every one of them was plotted at the 300 display ceiling and carried no information.") +
  theme_nc(6.4) +
  theme(plot.caption = element_text(size = 4.4, colour = "#666666", hjust = 0))
save_pub_r(p1d, file.path(outS, "SupplementaryS1d_pca_variance"), 100, 62)

## S2a -- bars were means with IQR error bars (a median-based spread); the point
## and whisker that replaced them threw away the shape of a score that is plainly
## bimodal in hepatocytes, so the panel now shows the distributions themselves.
## The grey fill that used to separate this panel from e and h was the flattest
## thing in Figure 1: six identical grey shapes for six different values. Two
## replacements were tried and both were wrong for the same reason - an indigo and
## then a magenta ramp, each re-encoding the median that the x position already
## shows, which is decoration competing with the data. The violins are now filled
## with Figure 1's own cell-type key, the exact six colours panels a and c use. That
## is information the panel did not carry before, it makes the row readable without
## the axis labels, and it introduces no new hue: the variety comes from reusing the
## figure's palette rather than from inventing a third one.
message("S2a")
ct <- read_tsv(one("results/block02_*/data/block02_scpagwas_celltype_summary.tsv"),
               show_col_types = FALSE)
trs <- read_tsv(one("results/block02_*/data/block02_scpagwas_cell_scores.tsv.gz"),
                show_col_types = FALSE) %>%
  filter(celltype %in% ct$celltype) %>%
  mutate(celltype = factor(celltype, ct$celltype[order(ct$trs_median)])) 
ctf <- ct %>% mutate(celltype = factor(celltype, levels(trs$celltype)))
# Figure 1's cell-type key, read off panel a: the same six colours, unchanged.
CT_PAL <- c(Fibroblast = "#C1666B", Endothelial = "#6A8EAE", Hepatocyte = "#7FB069",
            Myeloid = "#E3A857", B = "#5BC0BE", `T/NK` = "#8E7CC3")
xr <- as.numeric(quantile(trs$scPagwas_TRS, c(0.001, 0.999)))
gut <- diff(xr) * 0.17                      # a gutter on the right for the cell counts
p2a <- ggplot(trs, aes(scPagwas_TRS, celltype)) +
  geom_vline(xintercept = 0, colour = "#BBBBBB", linewidth = 0.3) +
  geom_violin(aes(fill = celltype), colour = "#4A4A4A", linewidth = 0.2,
              alpha = 0.88, scale = "width", trim = TRUE) +
  scale_fill_manual(values = CT_PAL, guide = "none") +
  geom_errorbarh(data = ctf, aes(y = celltype, xmin = trs_q1, xmax = trs_q3),
                 height = 0, linewidth = 0.9, colour = "#2B2B2B", inherit.aes = FALSE) +
  geom_point(data = ctf, aes(trs_median, celltype), size = 1.3, colour = "#1A1A1A",
             inherit.aes = FALSE) +
  geom_text(data = ctf, aes(y = celltype, label = comma(n_cells)), x = xr[2] + gut,
            hjust = 1, size = 1.85, colour = "#666666", inherit.aes = FALSE) +
  coord_cartesian(xlim = c(xr[1], xr[2] + gut), clip = "off") +
  scale_x_continuous(breaks = scales::pretty_breaks(4),
                     expand = expansion(mult = c(0.02, 0))) +
  scale_y_discrete(expand = expansion(add = 0.7)) +
  labs(x = "scPagwas trait-relevance score", y = NULL) +
  theme_nc(6.4)
save_pub_r(p2a, file.path(outM, "Figure1g_TRS_by_celltype"), 100, 58)

## S3c -- min-max scaling across three states forces the minimum to exactly 0
message("S3c")
ss <- read_tsv(one("results/block05_*/data/block05_state_summary.tsv"), show_col_types = FALSE) %>%
  select(MechanicalState, CytoTRACE = mean_CytoTRACE, Pseudotime = mean_pseudotime,
         `Mechanical score` = mean_mechanical_scoring) %>%
  pivot_longer(-MechanicalState, names_to = "metric", values_to = "v") %>%
  group_by(metric) %>% mutate(z = as.numeric(scale(v))) %>% ungroup() %>%
  mutate(MechanicalState = factor(MechanicalState, ORD),
         metric = factor(metric, c("CytoTRACE", "Pseudotime", "Mechanical score")))
p3c <- ggplot(ss, aes(MechanicalState, z, fill = MechanicalState)) +
  geom_hline(yintercept = 0, colour = "#999999", linewidth = 0.3) +
  geom_col(width = 0.68) +
  geom_text(aes(label = sprintf("%.2f", v), vjust = ifelse(z >= 0, -0.5, 1.4)),
            size = 1.8, colour = "#555555") +
  facet_wrap(~metric, nrow = 1) +
  scale_fill_manual(values = SC, guide = "none") +
  scale_y_continuous(expand = expansion(mult = 0.22)) +
  labs(x = NULL, y = "Within-metric z score",
       caption = "z score, not min-max: min-max scaling over three states forces the lowest state to exactly 0, so the LMS bars were invisible. Numbers above the bars are the raw means.") +
  theme_nc(6.4) +
  theme(strip.background = element_rect(fill = NC$strip_light, colour = NA),
        plot.caption = element_text(size = 4.4, colour = "#666666", hjust = 0))
save_pub_r(p3c, file.path(outM, "Figure2k_state_summary_z"), 110, 58)

## S7d -- external-cohort validation heat map carried no significance marks
message("S7d")
ev <- read_tsv(one("results/block13_*/data/block13_candidate_gse76427_gse54236_validation.tsv"),
               show_col_types = FALSE) %>%
  filter(gene_symbol %in% c("VEGFA", "LAMB1", "RAC1", "PLOD1")) %>%
  mutate(star = cut(adj.P.Val, c(-Inf, .001, .01, .05, Inf), c("***", "**", "*", "")),
         gene_symbol = factor(gene_symbol, rev(c("VEGFA", "LAMB1", "RAC1", "PLOD1"))))
p7d <- ggplot(ev, aes(dataset, gene_symbol, fill = logFC)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f%s", logFC, star)), size = 2.0) +
  scale_fill_gradient2(low = "#4E86B5", mid = "white", high = "#C94F53", midpoint = 0,
                       limits = c(-1, 1), oob = squish,
                       name = expression(log[2]~"FC (tumour - normal)")) +
  labs(x = NULL, y = NULL,
       caption = "*BH FDR < 0.05, **< 0.01, ***< 0.001. The earlier version showed one decimal and no significance marks, so a reader could not tell which cohorts reproduced.") +
  theme_nc(6.4) +
  theme(axis.text.y = element_text(face = "italic"), axis.line = element_blank(),
        axis.ticks = element_blank(), legend.position = "bottom",
        legend.key.width = unit(12, "mm"),
        plot.caption = element_text(size = 4.4, colour = "#666666", hjust = 0))
save_pub_r(p7d, file.path(outM, "Figure5f_candidate_external_validation"), 86, 46)

## S10a -- colour (NES) and size (FDR) were both near-constant
message("S10a")
ga <- read_tsv(one("results/block19_*/data/block19_single_gene_gsea_all.tsv"), show_col_types = FALSE)
gcol <- intersect(c("gene", "gene_symbol", "source"), names(ga))[1]
fix_acronyms <- function(x) {
  map <- c(Dna = "DNA", Rna = "RNA", Rrna = "rRNA", Mrna = "mRNA",
           Trna = "tRNA", Ncrna = "ncRNA", Atp = "ATP", Gtp = "GTP")
  # ignore.case: only the first word of each name is capitalised by
  # str_to_sentence, so "DNA-templated dna replication" has one of each.
  for (k in names(map))
    x <- gsub(paste0("\\b", k, "\\b"), map[[k]], x, perl = TRUE, ignore.case = TRUE)
  x
}
sel <- ga %>% filter(grepl("^GOBP", ID), NES > 0, p.adjust < 0.05) %>%
  # Two terms a gene, not three. Twelve rows over 45 mm is 3.7 mm each, and a
  # wrapped GO name needs two lines - the labels ran into one another.
  group_by(.data[[gcol]]) %>% slice_max(NES, n = 2, with_ties = FALSE) %>% ungroup()
d10 <- ga %>% semi_join(sel %>% distinct(ID), by = "ID") %>%
  filter(grepl("^GOBP", ID), .data[[gcol]] %in% c("VEGFA", "LAMB1", "RAC1", "PLOD1")) %>%
  mutate(gene = factor(.data[[gcol]], c("VEGFA", "LAMB1", "RAC1", "PLOD1")),
         # Keep every GO term complete. Wrapping provides enough room for the four
         # gene columns without silently dropping the end of long pathway names.
         # str_to_sentence lower-cases acronyms, so fix them after conversion.
         term = stringr::str_wrap(fix_acronyms(stringr::str_to_sentence(
           gsub("_", " ", sub("^GOBP_", "", ID)))), 26),
         sig = p.adjust < 0.05)
p10 <- ggplot(d10, aes(gene, reorder(term, NES), fill = NES)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(sig, "*", "")), size = 2.4, vjust = 0.72) +
  scale_fill_gradient2(low = "#6A8EAE", mid = "#F7F7F5", high = FIG6_HIGH, midpoint = 0,
                       name = "NES") +
  # The "asterisk, BH FDR < 0.05" sentence is prose and belongs in the figure legend.
  labs(x = NULL, y = NULL) +
  theme_nc(5.4) +
  theme(axis.text.y = element_text(size = 4.1, lineheight = 0.82),
        # four gene names across the 28 mm the tiles occupy ran into one another
        axis.text.x = element_text(size = 5.0, face = "italic", angle = 40, hjust = 1),
        axis.line = element_blank(), axis.ticks = element_blank(),
        legend.key.width = unit(1.6, "mm"), legend.key.height = unit(2.6, "mm"),
        plot.margin = margin(1, 1, 1, 1))
save_pub_r(p10, file.path(outM, "Figure6h_single_gene_GSEA"), 44, 45)

## S14e / S14f -- all CIs crossed zero; S14f had no uncertainty at all
message("S14e,f")
pc <- bind_rows(lapply(c("VEGFA", "LAMB1", "RAC1", "PLOD1"), function(g)
  read_tsv(one(sprintf("results/block29_*/data/block29_geneformer_percell_%s.tsv", g)),
           show_col_types = FALSE) %>% mutate(gene = g)))
vcol <- intersect(c("cosine_dist", "cosine_distance", "mean_cosine_dist", "dist"), names(pc))[1]
smry <- read_tsv(one("results/block29_*/data/block29_geneformer_percell_summary.tsv"),
                 show_col_types = FALSE) %>%
  mutate(se = std_cosine_dist / sqrt(n_cells),
         lo = mean_cosine_dist - 1.96 * se, hi = mean_cosine_dist + 1.96 * se,
         gene = factor(gene, c("VEGFA", "LAMB1", "RAC1", "PLOD1")),
         zero_frac = NA_real_)
pcz <- pc %>% group_by(gene) %>%
  summarise(zero = mean(.data[[vcol]] == 0, na.rm = TRUE), .groups = "drop")
smry <- smry %>% select(-zero_frac) %>% left_join(pcz, by = "gene")
p14 <- ggplot(smry, aes(gene, mean_cosine_dist)) +
  geom_hline(yintercept = 0, colour = "#333333", linewidth = 0.4) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.18, linewidth = 0.5) +
  geom_point(aes(colour = gene), size = 2.4) +
  geom_text(aes(label = sprintf("median 0\n%.0f%% of cells unchanged", 100 * zero)),
            y = max(smry$hi) * 1.12, size = 1.75, colour = "#666666", lineheight = 1.1) +
  scale_colour_manual(values = c(VEGFA = "#C94F53", LAMB1 = "#4E86B5",
                                 RAC1 = "#56A057", PLOD1 = "#E0A33A"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.30))) +
  labs(x = NULL, y = "Mean cosine distance",
       caption = "Mean with 95% CI and an explicit zero line. No gene's effect is separable from zero and the median per-cell distance is 0 for every gene, so this is a null result; the earlier panel omitted the zero line and the companion state panel omitted uncertainty entirely.") +
  theme_nc(6.4) +
  theme(axis.text.x = element_text(face = "italic"),
        plot.caption = element_text(size = 4.4, colour = "#666666", hjust = 0))
save_pub_r(p14, file.path(outS, "SupplementaryS14e_geneformer_null"), 100, 62)

## S16a,b -- the hydrogen-bond "box" was a single observation
message("S16a,b")
plip <- read_tsv(one("results/block26_*/data/block26_best_pair_plip_style_interactions.tsv"),
                 show_col_types = FALSE) %>%
  mutate(interaction_type = factor(interaction_type,
                                   c("close contact", "hydrophobic contact", "hydrogen bond")))
cnt <- plip %>% count(interaction_type, name = "n")
p16_violin <- plip %>% group_by(interaction_type) %>% filter(n() >= 2) %>% ungroup()
p16_fill <- c(`close contact` = "#536DFE",
              `hydrophobic contact` = "#FF5364",
              `hydrogen bond` = "#FFC400")
p16_line <- c(`close contact` = "#3048C7",
              `hydrophobic contact` = "#D62E43",
              `hydrogen bond` = "#C58E00")
p16 <- ggplot(plip, aes(interaction_type, distance_angstrom,
                        fill = interaction_type, colour = interaction_type)) +
  geom_violin(data = p16_violin, width = 0.82, trim = TRUE,
              alpha = 0.68, linewidth = 0.65, show.legend = FALSE) +
  geom_boxplot(data = p16_violin, width = 0.14, outlier.shape = NA,
               fill = "white", alpha = 0.78, linewidth = 0.55,
               show.legend = FALSE) +
  ggbeeswarm::geom_quasirandom(width = 0.18, size = 1.75, shape = 21,
                               alpha = 0.90, colour = "white", stroke = 0.32) +
  geom_text(data = cnt, aes(interaction_type, y = max(plip$distance_angstrom) + 0.18,
                            label = paste0("n = ", n)), inherit.aes = FALSE,
            size = 1.9, colour = "#666666") +
  scale_fill_manual(values = p16_fill, guide = "none") +
  scale_colour_manual(values = p16_line, guide = "none") +
  scale_x_discrete(labels = function(x) stringr::str_wrap(x, 10)) +
  labs(x = NULL, y = "Contact distance (A)") +
  theme_nc(6.4) +
  theme(panel.grid.major.y = element_line(colour = "#E7E7E7", linewidth = 0.3),
        panel.grid.minor = element_blank())
save_pub_r(p16, file.path(outM, "Figure8g_PLIP_contacts"), 90, 62)

message("done")

## Figure 6n is no longer built here.
## The version in this block counted every MAF row - silent, intronic and UTR
## variants included - and used the samples carrying a call (147 high, 148 low)
## as the denominator instead of the 152 tumors in each risk group. Both raised
## the rates, most of all for the long passenger genes, and the panel therefore
## disagreed with block23_top20_common_mutation_frequency_by_risk.tsv and with
## the supplementary panel built from it. The corrected panel is built by
## code_main_figures/PANEL_FIX_6n.R; running this script no longer overwrites
## it. Do not restore this block.
