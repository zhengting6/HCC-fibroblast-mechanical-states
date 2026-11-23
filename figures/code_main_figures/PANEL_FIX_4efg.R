#!/usr/bin/env Rscript
# Figure 4 e, f, g redrawn.
#
# All three carry the same finding - the high-mechanical state accumulates along the
# spatial trajectory - and all three currently hide it. e and g were anchored at zero
# on a 0-50% axis to avoid exaggerating a small change, which is honest about the
# magnitude and useless about the result: three flat lines across 33%, the whole
# effect squeezed into a tenth of the panel.
#
# The effect is small in share and large in consistency:
#
#   HMS  bin 1 33.37%  ->  bin 12 37.01%   +3.64 pp,  rises in 12 of 12 sections
#   LMS  bin 1 33.36%  ->  bin 12 30.71%   -2.65 pp,  falls in 12 of 12 sections
#   MMS  bin 1 33.27%  ->  bin 12 32.28%   -0.99 pp,  mixed, 4 of 12 rise
#
# So the axis is not the thing to argue about: what to plot is. Each panel now shows
# the deviation from equal share in percentage points against a real zero (equal
# share, and for g each patient's own adjacent-normal level), with every section or
# patient drawn. The reader sees the size AND that it is not one outlier section.
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr); library(scales)
})
root <- Sys.getenv("LIHC_ROOT", ".")
proj <- file.path(root, "figures")
source(file.path(proj, "code_main_figures/style.R"))
out <- file.path(proj, "main_figures/enrichment_panels")
one <- function(p) Sys.glob(file.path(root, p))[[1]]
ORD <- c("LMS", "MMS", "HMS"); SC <- c(LMS = NC$LMS, MMS = NC$MMS, HMS = NC$HMS)
EQ <- 1 / 3

ab <- read_tsv(one("results/block11_*/data/block11_state_abundance_along_spatial_pseudotime.tsv"),
               show_col_types = FALSE)

## e -- every section's own trajectory, as deviation from equal share
per <- ab %>%
  select(sample, bin = trajectory_bin, LMS = LMS_share_mean,
         MMS = MMS_share_mean, HMS = HMS_share_mean) %>%
  pivot_longer(c(LMS, MMS, HMS), names_to = "state", values_to = "share") %>%
  mutate(state = factor(state, ORD), dev = (share - EQ) * 100)
avg <- per %>% group_by(state, bin) %>% summarise(dev = mean(dev), .groups = "drop")

p_e <- ggplot(per, aes(bin, dev, colour = state)) +
  geom_hline(yintercept = 0, colour = "#8A8A8A", linewidth = 0.35) +
  geom_line(aes(group = interaction(sample, state)), linewidth = 0.25, alpha = 0.32) +
  geom_line(data = avg, aes(group = state), linewidth = 0.9) +
  geom_point(data = avg, size = 1.0) +
  facet_wrap(~state, nrow = 1) +
  scale_colour_manual(values = SC, guide = "none") +
  scale_x_continuous(breaks = c(1, 4, 8, 12), expand = expansion(mult = 0.04)) +
  scale_y_continuous(labels = function(v) sprintf("%+g", v)) +
  labs(x = "Spatial-pseudotime bin", y = "Share minus equal share (pp)") +
  theme_nc(6.6) +
  theme(strip.background = element_rect(fill = NC$strip_light, colour = NA),
        strip.text = element_text(face = "bold", size = 6.4),
        panel.spacing = unit(2.6, "mm"),
        panel.grid.major.y = element_line(colour = "#E4E4E4", linewidth = 0.25))

## f -- per-section concordance, sorted, with the sign of each section made explicit
cc <- read_tsv(one("results/block11_*/data/block11_spatial_trajectory_by_sample.tsv"),
               show_col_types = FALSE) %>%
  transmute(sample, HMS = hms_pseudotime_spearman_r, LMS = lms_pseudotime_spearman_r) %>%
  mutate(sample = reorder(sample, HMS))
ccl <- cc %>% pivot_longer(c(LMS, HMS), names_to = "state", values_to = "rho") %>%
  mutate(state = factor(state, c("LMS", "HMS")))

p_f <- ggplot(cc) +
  geom_vline(xintercept = 0, colour = "#8A8A8A", linewidth = 0.35) +
  geom_segment(aes(x = LMS, xend = HMS, y = sample, yend = sample),
               colour = "#C9C9C9", linewidth = 0.7) +
  geom_point(data = ccl, aes(rho, sample, fill = state), shape = 21, size = 1.9,
             stroke = 0.25, colour = "white") +
  scale_fill_manual(values = c(LMS = NC$LMS, HMS = NC$HMS), name = NULL) +
  scale_x_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.5)) +
  labs(x = expression("Spearman " * rho * " with spatial pseudotime"), y = NULL) +
  theme_nc(6.6) +
  # no corner of the plot is free once the sections are sorted - the dumbbells
  # sweep across the whole width - so the key sits above the panel
  theme(legend.position = "top", legend.justification = "left",
        legend.margin = margin(0, 0, -1, 0), legend.direction = "horizontal",
        legend.key.size = unit(2.4, "mm"), legend.text = element_text(size = 5.6),
        legend.background = element_blank(),
        panel.grid.major.y = element_line(colour = "#EDEDED", linewidth = 0.25),
        axis.text.y = element_text(size = 5.6))

## g -- the site gradient, paired inside each patient
site <- ab %>%
  mutate(patient = substr(sample, 5, 5),
         site = factor(substr(sample, nchar(sample), nchar(sample)), c("N", "L", "T"),
                       c("Adjacent", "Margin", "Tumour"))) %>%
  select(patient, site, LMS = LMS_share_mean, MMS = MMS_share_mean, HMS = HMS_share_mean) %>%
  pivot_longer(c(LMS, MMS, HMS), names_to = "state", values_to = "share") %>%
  group_by(patient, site, state) %>% summarise(share = mean(share), .groups = "drop") %>%
  group_by(patient, state) %>%
  # each patient is their own control: plot the change from that patient's
  # adjacent-normal section, so four patients at four baselines still superimpose
  mutate(dev = (share - share[site == "Adjacent"]) * 100) %>%
  ungroup() %>% mutate(state = factor(state, ORD))
gm <- site %>% group_by(state, site) %>% summarise(dev = mean(dev), .groups = "drop")

p_g <- ggplot(site, aes(site, dev, colour = state)) +
  geom_hline(yintercept = 0, colour = "#8A8A8A", linewidth = 0.35) +
  geom_line(aes(group = interaction(patient, state)), linewidth = 0.3, alpha = 0.45) +
  geom_point(size = 0.9, alpha = 0.8) +
  geom_line(data = gm, aes(group = state), linewidth = 1.0) +
  geom_point(data = gm, size = 1.6) +
  facet_wrap(~state, nrow = 1) +
  scale_colour_manual(values = SC, guide = "none") +
  scale_y_continuous(labels = function(v) sprintf("%+g", v)) +
  labs(x = NULL, y = "Change from adjacent normal (pp)") +
  theme_nc(6.6) +
  theme(strip.background = element_rect(fill = NC$strip_light, colour = NA),
        strip.text = element_text(face = "bold", size = 6.4),
        panel.spacing = unit(2.6, "mm"),
        # three site names in a 28 mm facet collide at 5.8 pt
        axis.text.x = element_text(size = 5.2),
        panel.grid.major.y = element_line(colour = "#E4E4E4", linewidth = 0.25))

save_pub_r(p_e, file.path(out, "Figure4e_state_share_deviation"), 104, 48)
save_pub_r(p_f, file.path(out, "Figure4f_section_concordance"), 72, 48)
save_pub_r(p_g, file.path(out, "Figure4g_site_gradient_paired"), 80, 56)

cat("\nper-section direction along pseudotime (bin 1 -> 12)\n")
print(per %>% filter(bin %in% c(1, 12)) %>%
        select(sample, state, bin, dev) %>%
        pivot_wider(names_from = bin, values_from = dev, names_prefix = "b") %>%
        group_by(state) %>%
        summarise(rising = sum(b12 > b1), n = n(),
                  mean_change = mean(b12 - b1), .groups = "drop"))

## h -- not redrawn: it is g's HMS facet with a different baseline.
# The old h ("Paired HMS spatial gradient", 4 patients across Adjacent/Margin/Tumour)
# plots exactly the quantity g now plots in its third facet, paired the same way. Two
# panels for one result is the reason this block of the figure reads as repetition.
# So h is dropped and the letters move up; nothing is lost from the record.

## i -- trajectory gene trends, ordered by the thing the panel is about
# The promoted version printed all 72 z scores inside the cells at ~2 pt, in the
# order the matrix happened to arrive, so neither the colour nor the number could be
# read and the two directions were interleaved. Genes are sorted by HMS minus LMS and
# split into the two directions; the colour carries the value, as it should.
# Grouping by the sign of HMS minus LMS throws away the middle point, which is the
# one thing this panel is about. Four genes peak at MMS, and two of them (NDUFA4L2,
# SMARCB1) have a positive HMS-LMS difference while their HMS z score is at or below
# zero - labelling those "up in HMS" states the opposite of what the row shows. The
# shape of the trend across all three states decides the group.
gt <- read_tsv(one("results/block11_*/data/block11_trajectory_gene_trend_matrix.tsv"),
               show_col_types = FALSE) %>% rename(gene = 1) %>%
  mutate(delta = HMS - LMS,
         shape = case_when(LMS < MMS & MMS < HMS ~ "Rises to HMS",
                           LMS > MMS & MMS > HMS ~ "Falls to HMS",
                           MMS > pmax(LMS, HMS)  ~ "Peaks at MMS",
                           TRUE                  ~ "Dips at MMS"),
         # two short lines: a rotated strip label does not fit beside a four-row
         # block, and the long form was clipped to "aks at MM"
         shape = factor(shape, c("Rises to HMS", "Peaks at MMS", "Dips at MMS",
                                 "Falls to HMS"),
                        labels = c("Rises\nto HMS", "Peaks\nat MMS",
                                   "Dips\nat MMS", "Falls\nto HMS"))) %>%
  mutate(shape = droplevels(shape)) %>%
  arrange(shape, desc(delta)) %>% mutate(gene = factor(gene, rev(unique(gene))))
gtl <- gt %>% pivot_longer(c(LMS, MMS, HMS), names_to = "state", values_to = "z") %>%
  mutate(state = factor(state, ORD))
lim <- max(abs(gtl$z))

p_i <- ggplot(gtl, aes(state, gene, fill = z)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  facet_grid(shape ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradient2(low = NC$LMS, mid = "white", high = NC$HMS, midpoint = 0,
                       limits = c(-lim, lim), name = "Row z score",
                       # raster = FALSE: the default colour bar is a 1 x 300 pixel
                       # bitmap, the only embedded image left in any drawn panel
                       guide = guide_colourbar(title.position = "top", raster = FALSE)) +
  labs(x = NULL, y = NULL) +
  theme_nc(6.4) +
  theme(axis.text.y = element_text(size = 5.4, face = "italic"),
        axis.text.x = element_text(size = 5.8),
        axis.line = element_blank(), axis.ticks = element_blank(),
        strip.background = element_rect(fill = NC$strip_light, colour = NA),
        strip.text.y.left = element_text(angle = 0, face = "bold", size = 5.2,
                                         lineheight = 0.95),
        strip.placement = "outside",
        legend.key.width = unit(2.2, "mm"), legend.key.height = unit(6, "mm"),
        legend.title = element_text(size = 5.4), legend.text = element_text(size = 5))

## i -- section-level Moran's I spatial autocorrelation.
mi <- read_tsv(one("results/block11_*/data/block11_morans_i_by_section.tsv"),
               show_col_types = FALSE) %>%
  mutate(state = factor(state, ORD),
         variable = factor(variable, c("abundance", "share"),
                           c("Raw abundance", "Within-spot share")))
mid <- mi %>% group_by(variable, state) %>%
  summarise(m = median(morans_i), .groups = "drop")

p_j <- ggplot(mi, aes(morans_i, state, colour = state)) +
  geom_vline(xintercept = 0, colour = "#8A8A8A", linewidth = 0.35) +
  geom_point(size = 0.85, alpha = 0.75,
             position = position_nudge(y = 0.16)) +
  geom_segment(data = mid, aes(x = m, xend = m, y = as.numeric(state) - 0.26,
                               yend = as.numeric(state) + 0.08),
               linewidth = 0.8) +
  facet_wrap(~variable, nrow = 1) +
  scale_colour_manual(values = SC, guide = "none") +
  scale_x_continuous(limits = c(0, NA), breaks = seq(0, 0.8, 0.2)) +
  labs(x = "Moran's I", y = NULL) +
  theme_nc(6.6) +
  theme(strip.background = element_rect(fill = NC$strip_light, colour = NA),
        strip.text = element_text(face = "bold", size = 5.8),
        panel.spacing = unit(2.2, "mm"),
        axis.text.x = element_text(size = 5.2),
        panel.grid.major.x = element_line(colour = "#E4E4E4", linewidth = 0.25))

save_pub_r(p_i, file.path(out, "Figure4h_trajectory_gene_trends"), 52, 56)
save_pub_r(p_j, file.path(out, "Figure4i_morans_i_by_section"), 44, 56)
cat("\nMoran's I: 36 abundance + 36 share tests, min",
    sprintf("%.3f", min(mi$morans_i)), " max FDR", sprintf("%.4f", max(mi$bh_fdr)), "\n")
cat("genes monotone across LMS->MMS->HMS:",
    sum((gt$LMS < gt$MMS & gt$MMS < gt$HMS) | (gt$LMS > gt$MMS & gt$MMS > gt$HMS)),
    "of", nrow(gt), "\n")
