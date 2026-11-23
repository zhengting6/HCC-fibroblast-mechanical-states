#!/usr/bin/env Rscript
# Figure 5 a, h, i, l, o redrawn.
#
# a and o were unreadable rather than wrong: a drew its points as hollow rings, so
# the module colour survived only as a hairline, and o put ten small dots on a dark
# sequential ramp whose top half is indistinguishable. h, i and l were the drawing
# problems: three lone dots on a half-empty axis, a four-row forest plot with no
# context, and a panel titled "risk and survival status" that plots only the risk
# score - which is monotone by construction and therefore says nothing on its own.
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr); library(scales)
  library(stringr); library(survival)
})
root <- Sys.getenv("LIHC_ROOT", ".")
proj <- file.path(root, "figures")
source(file.path(proj, "code_main_figures/style.R"))
out <- file.path(proj, "main_figures/enrichment_panels")
one <- function(p) Sys.glob(file.path(root, p))[[1]]
RED <- NC$HMS; BLUE <- "#4E86B5"

## a -- hdWGCNA module score difference, HMS minus LMS
# The module names are the colours, so the y axis already is the legend: the old key
# repeated it and cost a quarter of the panel. Points are filled, not hollow rings.
me <- read_tsv(one("results/block12_*/data/block12_hdWGCNA_module_HMS_enrichment.tsv"),
               show_col_types = FALSE) %>%
  transmute(module, delta = delta_score_HMS_vs_LMS,
            assoc = module %in% c("turquoise", "black", "green", "red")) %>%
  arrange(delta) %>% mutate(module = factor(module, module))
MODCOL <- c(turquoise = "#1FA8A0", black = "#3A3A3A", green = "#4F9C50", red = "#C94F53")

p_a <- ggplot(me, aes(delta, module)) +
  # a segment to the panel edges, not geom_vline: an infinite line is cut off by the
  # panel's clip region, and PowerPoint's Convert to Shape throws clipping away, so
  # the line escapes across the slide. -Inf/Inf resolve to the panel edges at draw
  # time, which makes this a finite segment with nothing left to clip.
  annotate("segment", x = 0, xend = 0, y = -Inf, yend = Inf,
           colour = "#8A8A8A", linewidth = 0.35) +
  geom_segment(aes(x = 0, xend = delta, yend = module, colour = assoc),
               linewidth = 0.45) +
  geom_point(aes(fill = ifelse(assoc, as.character(module), "other")),
             shape = 21, size = 2.1, stroke = 0.3, colour = "#2B2B2B") +
  geom_text(data = filter(me, assoc), aes(label = sprintf("%+.2f", delta)),
            hjust = -0.35, size = 1.85, colour = "#2B2B2B") +
  scale_fill_manual(values = c(MODCOL, other = "#DCDCDC"), guide = "none") +
  scale_colour_manual(values = c(`TRUE` = "#6E6E6E", `FALSE` = "#D2D2D2"), guide = "none") +
  # +0.99 sits at the axis maximum and its label needs room beyond it
  scale_x_continuous(expand = expansion(mult = c(0.06, 0.30))) +
  # the device drops U+2212 in this axis title, so the word is spelled out
  labs(x = "Module score (HMS - LMS)", y = NULL) +
  theme_nc(6.6) +
  theme(axis.text.y = element_text(size = 5.2),
        panel.grid.major.y = element_line(colour = "#EFEFEF", linewidth = 0.25))

## h -- model performance across training, cross-validation and validation cohorts.
bm <- read_tsv(one("results/block15_*/data/block15_best_model.tsv"), show_col_types = FALSE)

# Recompute 95% percentile intervals from 1,000 patient-level bootstrap resamples
# using the stored predictions. The apparent fit is reported without an interval.
boot_c <- function(time, event, score, R = 1000, seed = 7) {
  set.seed(seed)
  v <- vapply(seq_len(R), function(i) {
    j <- sample.int(length(time), replace = TRUE)
    if (sum(event[j]) < 2) return(NA_real_)
    unname(survival::concordance(survival::Surv(time[j], event[j]) ~ score[j],
                                 reverse = TRUE)$concordance)
  }, numeric(1))
  unname(quantile(v, c(0.025, 0.975), na.rm = TRUE))
}
tcga <- read_tsv(one("results/block15_*/data/block15_tcga_risk_scores.tsv"),
                 show_col_types = FALSE)
cvp <- read_tsv(one("results/block15_*/data/block15_tcga_cv_predictions.tsv"),
                show_col_types = FALSE) %>% filter(model_id == bm$model_id)
tcv <- tcga %>% inner_join(cvp, by = "sample_id")
gse <- read_tsv(one("results/block15_*/data/block15_gse14520_risk_scores.tsv"),
                show_col_types = FALSE)
b_cv  <- boot_c(tcv$surv_time, tcv$surv_event, tcv$cv_risk_score)
b_ext <- boot_c(gse$surv_time, gse$surv_event, gse$risk_score)

ci <- tibble(
  what = factor(c("TCGA-LIHC\napparent (in-sample)", "TCGA-LIHC\n10-fold CV",
                  "GSE14520\nexternal"),
                levels = c("GSE14520\nexternal", "TCGA-LIHC\n10-fold CV",
                           "TCGA-LIHC\napparent (in-sample)")),
  cindex = c(bm$tcga_apparent_cindex, bm$tcga_cv_cindex, bm$gse14520_cindex),
  honest = c(FALSE, TRUE, TRUE),
  lo = c(NA, b_cv[1], b_ext[1]), hi = c(NA, b_cv[2], b_ext[2]))

p_h <- ggplot(ci, aes(cindex, what)) +
  annotate("rect", xmin = 0.5, xmax = 1.0, ymin = -Inf, ymax = Inf,
           fill = "#F7F7F7") +
  # a segment to the panel edges, not geom_vline: an infinite line is cut off by the
  # panel's clip region, and PowerPoint's Convert to Shape throws clipping away, so
  # the line escapes across the slide. -Inf/Inf resolve to the panel edges at draw
  # time, which makes this a finite segment with nothing left to clip.
  annotate("segment", x = 0.5, xend = 0.5, y = -Inf, yend = Inf, linetype = "22",
           colour = "#9A9A9A", linewidth = 0.35) +
  # the optimism gap, drawn rather than left to be inferred. A discrete y scale
  # takes a level, not a number, so the bracket is nudged off the apparent row.
  geom_segment(data = tibble(y = ci$what[1]),
               aes(x = bm$tcga_cv_cindex, xend = bm$tcga_apparent_cindex,
                   y = y, yend = y), inherit.aes = FALSE,
               position = position_nudge(y = -0.42),
               colour = "#8A8A8A", linewidth = 0.3,
               arrow = arrow(length = unit(1, "mm"), ends = "both", type = "closed")) +
  geom_text(data = tibble(y = ci$what[1]),
            aes(x = mean(c(bm$tcga_cv_cindex, bm$tcga_apparent_cindex)), y = y,
                label = sprintf("optimism %+.3f",
                                bm$tcga_apparent_cindex - bm$tcga_cv_cindex)),
            inherit.aes = FALSE, position = position_nudge(y = -0.26),
            size = 1.8, colour = "#6E6E6E") +
  geom_segment(aes(x = 0.5, xend = cindex, yend = what, colour = honest),
               linewidth = 0.5) +
  geom_segment(data = filter(ci, !is.na(lo)),
               aes(x = lo, xend = hi, y = what, yend = what),
               linewidth = 0.55, colour = "#A24E52") +
  geom_point(aes(fill = honest), shape = 21, size = 2.4, stroke = 0.3,
             colour = "#2B2B2B") +
  geom_text(aes(label = sprintf("%.3f", cindex)), hjust = -0.35, size = 1.9,
            colour = "#2B2B2B") +
  scale_fill_manual(values = c(`TRUE` = RED, `FALSE` = "#FFFFFF"), guide = "none") +
  scale_colour_manual(values = c(`TRUE` = "#C9A3A5", `FALSE` = "#D2D2D2"),
                      guide = "none") +
  # 38 mm does not hold six tick labels plus a full axis title
  scale_x_continuous(limits = c(0.5, 1.10), breaks = c(0.5, 0.75, 1.0)) +
  labs(x = "C-index", y = NULL) +
  theme_nc(6.6) +
  theme(axis.text.y = element_text(size = 5.6, lineheight = 0.95),
        panel.grid.major.x = element_line(colour = "#E8E8E8", linewidth = 0.25))

## i -- the four model genes against the 54 they were chosen from
# A four-row forest plot on an axis running to 2.0 is mostly empty, and it cannot
# answer the question it invites: are these four the strong ones? The other 50
# candidates are drawn behind them, so the reader sees where the four sit.
ucox <- read_tsv(one("results/block15_*/data/block15_univariate_cox_ph.tsv"),
                 show_col_types = FALSE)
SEL <- c("LAMB1", "RAC1", "PLOD1", "VEGFA")
sel <- ucox %>% filter(gene_symbol %in% SEL) %>% arrange(HR) %>%
  mutate(gene_symbol = factor(gene_symbol, gene_symbol))
rest <- ucox %>% filter(!gene_symbol %in% SEL)
yr <- c(0.4, length(SEL) + 0.75)

p_i <- ggplot() +
  # a segment to the panel edges, not geom_vline: an infinite line is cut off by the
  # panel's clip region, and PowerPoint's Convert to Shape throws clipping away, so
  # the line escapes across the slide. -Inf/Inf resolve to the panel edges at draw
  # time, which makes this a finite segment with nothing left to clip.
  annotate("segment", x = 1, xend = 1, y = -Inf, yend = Inf,
           colour = "#8A8A8A", linewidth = 0.35) +
  # the other 50 candidates, as a strip of hazard ratios behind the four
  geom_point(data = rest, aes(HR, y = yr[2]), size = 0.55, alpha = 0.45,
             colour = "#BDBDBD",
             position = position_jitter(height = 0.1, seed = 3)) +
  annotate("text", x = min(ucox$HR), y = yr[2] + 0.22, hjust = 0, size = 1.7,
           colour = "#7A7A7A", label = sprintf("other %d candidates", nrow(rest))) +
  geom_segment(data = sel, aes(x = lower95, xend = upper95, y = gene_symbol,
                               yend = gene_symbol),
               linewidth = 0.5, colour = "#A24E52") +
  geom_point(data = sel, aes(HR, gene_symbol), size = 1.9, shape = 21,
             fill = RED, colour = "#2B2B2B", stroke = 0.3) +
  geom_text(data = sel, aes(x = max(ucox$upper95) * 1.02, y = gene_symbol,
                            label = sprintf("%.2f (%.2f-%.2f)", HR, lower95, upper95)),
            hjust = 0, size = 1.7, colour = "#2B2B2B") +
  # 1.25 and 1.50 collide at this width on a log axis
  scale_x_continuous(trans = "log", breaks = c(1, 1.5, 2),
                     limits = c(min(ucox$lower95) * 0.98, max(ucox$upper95) * 1.75)) +
  scale_y_discrete(limits = levels(sel$gene_symbol), expand = expansion(add = c(0.6, 1.1))) +
  labs(x = "Univariate hazard ratio (95% CI)", y = NULL) +
  theme_nc(6.6) +
  theme(axis.text.y = element_text(face = "italic", size = 6),
        panel.grid.major.y = element_line(colour = "#EFEFEF", linewidth = 0.25))

## l -- risk score and survival status in both cohorts.
# GSE14520 follow-up is in years; TCGA follow-up is in days.
rs <- bind_rows(
  tcga %>% transmute(cohort = "TCGA-LIHC", surv_event, risk_score, risk_group,
                     years = surv_time / 365.25),
  gse %>% transmute(cohort = "GSE14520", surv_event, risk_score, risk_group,
                    years = surv_time)) %>%
  mutate(cohort = factor(cohort, c("TCGA-LIHC", "GSE14520"))) %>%
  group_by(cohort) %>% arrange(risk_score, .by_group = TRUE) %>%
  mutate(rank = row_number(),
         group = factor(risk_group, c("Low", "High")),
         status = factor(ifelse(surv_event == 1, "Death", "Censored"),
                         c("Censored", "Death"))) %>% ungroup()
cuts <- rs %>% group_by(cohort) %>% summarise(x = sum(group == "Low") + 0.5,
                                              .groups = "drop")

p_l <- ggplot(rs, aes(rank, years)) +
  # a segment to the panel edges, not geom_vline: an infinite line is cut off by the
  # panel's clip region, and PowerPoint's Convert to Shape throws clipping away, so
  # the line escapes across the slide. -Inf/Inf resolve to the panel edges at draw
  # time, which makes this a finite segment with nothing left to clip.
  geom_segment(data = cuts, aes(x = x, xend = x, y = -Inf, yend = Inf),
               inherit.aes = FALSE, linetype = "22",
               colour = "#9A9A9A", linewidth = 0.35) +
  geom_point(aes(colour = status, shape = status), size = 0.7, stroke = 0.3) +
  scale_colour_manual(values = c(Censored = "#BFC9D1", Death = RED), name = NULL) +
  scale_shape_manual(values = c(Censored = 1, Death = 16), name = NULL) +
  facet_wrap(~cohort, nrow = 1, scales = "free_x") +
  scale_x_continuous(expand = expansion(mult = 0.03)) +
  labs(x = "Patients ordered by risk score", y = "Follow-up (years)") +
  theme_nc(6.6) +
  theme(strip.background = element_rect(fill = NC$strip_light, colour = NA),
        strip.text = element_text(face = "bold", size = 5.6),
        legend.position = c(0.19, 0.90), legend.key.size = unit(2.2, "mm"),
        legend.text = element_text(size = 5.4), legend.background = element_blank(),
        panel.grid.major.y = element_line(colour = "#EFEFEF", linewidth = 0.25))

## o -- the same ten terms, at a size and contrast that can be read
# The dots were small and the sequential ramp saturated: every term above about
# 10 on -log10 FDR rendered as the same near-black red. The ramp now starts light,
# the dots are larger, and the two axes keep their meaning.
go <- read_tsv(one("results/block14_*/data/block14_go_enrichment_all.tsv"),
               show_col_types = FALSE)
TERMS <- c("fibrillar collagen trimer", "fibrillar collagen",
           "platelet-derived growth factor binding", "complex of collagen trimers",
           "collagen fibril organization", "protein hydroxylation",
           "collagen-activated signaling pathway",
           "collagen-activated tyrosine kinase receptor signaling pathway",
           "skin morphogenesis", "regulation of plasminogen activation")
gd <- go %>% filter(tolower(Description) %in% TERMS) %>%
  mutate(neglog10FDR = -log10(p.adjust),
         lab = sub("^(.)", "\\U\\1", Description, perl = TRUE),
         # "Collagen-activated tyrosine kinase receptor signaling pathway" is 61
         # characters; unwrapped it took the whole panel and left no plot area
         lab = stringr::str_wrap(lab, 34),
         lab = factor(lab, rev(unique(lab[order(FoldEnrichment)]))))

p_o <- ggplot(gd, aes(FoldEnrichment, lab)) +
  geom_segment(aes(x = min(gd$FoldEnrichment) - 4, xend = FoldEnrichment, yend = lab),
               colour = "#E4E4E4", linewidth = 0.3) +
  geom_point(aes(size = Count, fill = neglog10FDR), shape = 21, stroke = 0.25,
             colour = "#2B2B2B") +
  scale_fill_gradientn(colours = c("#FDEEEC", "#F3C3BD", "#DE9389", "#C05B5E", "#8E2831"),
                       name = expression(-log[10] * " BH FDR"),
                       guide = guide_colourbar(title.position = "top", raster = FALSE)) +
  scale_size_area(max_size = 3.6, breaks = c(3, 7, 18), name = "Genes") +
  scale_x_continuous(limits = c(min(gd$FoldEnrichment) - 4, max(gd$FoldEnrichment) + 4)) +
  labs(x = "Fold enrichment", y = NULL) +
  theme_nc(6.6) +
  theme(axis.text.y = element_text(size = 5.4, lineheight = 0.9),
        legend.key.width = unit(2.0, "mm"), legend.key.height = unit(4.5, "mm"),
        legend.title = element_text(size = 5.4), legend.text = element_text(size = 5.2),
        legend.spacing.y = unit(0.8, "mm"), legend.margin = margin(1, 0, 1, 0),
        panel.grid.major.y = element_line(colour = "#F2F2F2", linewidth = 0.25))

# Drawn at the size the assembler PLACES them at, not at a comfortable drawing
# size: Figure 5 puts four panels in a row, so a panel drawn 76 mm wide is squeezed
# to 36 mm on the page and its 6 pt type lands at 2.8 pt. o is the exception - ten
# wrapped GO terms do not fit 40 mm - so it shares a two-panel row instead.
save_pub_r(p_a, file.path(out, "Figure5a_module_score_delta"), 43, 37)
save_pub_r(p_h, file.path(out, "Figure5h_cindex_internal_external"), 43, 31)
save_pub_r(p_i, file.path(out, "Figure5i_univariate_cox"), 49, 35)
save_pub_r(p_l, file.path(out, "Figure5l_risk_and_survival"), 89, 31)
save_pub_r(p_o, file.path(out, "Figure5o_go_enrichment"), 108, 58)

cat("\nbootstrap 95% CI  CV", sprintf("%.3f-%.3f", b_cv[1], b_cv[2]),
    " external", sprintf("%.3f-%.3f", b_ext[1], b_ext[2]), "\n")
cat("C-index  apparent", sprintf("%.3f", bm$tcga_apparent_cindex),
    " CV", sprintf("%.3f", bm$tcga_cv_cindex),
    " external", sprintf("%.3f", bm$gse14520_cindex), "\n")
cat("univariate Cox: ", nrow(ucox), " candidates, ",
    sum(ucox$p_value < 0.05), " with P < 0.05; the four model genes rank ",
    paste(match(SEL, ucox$gene_symbol[order(-ucox$HR)]), collapse = ", "),
    " by hazard ratio\n", sep = "")
print(rs %>% group_by(cohort) %>%
        summarise(n = n(), deaths = sum(surv_event),
                  deaths_high = sum(surv_event[group == "High"]), .groups = "drop"))
