#!/usr/bin/env Rscript
# Replot Block17: risk score & key genes vs clinical features.
# Reads precomputed TSVs in data/. Does NOT recompute analyses.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(data.table)
  library(scales)
})

find_project_root <- function() {
  d <- tryCatch({
    args <- commandArgs(trailingOnly = FALSE)
    file_arg <- args[grep("^--file=", args)]
    if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1])))
    else getwd()
  }, error = function(e) getwd())
  for (i in 1:10) {
    if (dir.exists(file.path(d, "analysis")) && dir.exists(file.path(d, "data"))) return(d)
    parent <- dirname(d); if (parent == d) break; d <- parent
  }
  stop("Cannot find project root")
}
PROJECT_ROOT <- find_project_root()
setwd(PROJECT_ROOT)

block_dir <- file.path(PROJECT_ROOT, "results", "block17_gene_risk_clinical_association")
data_dir  <- file.path(block_dir, "data")
fig_dir   <- file.path(block_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

GENES <- c("VEGFA", "LAMB1", "RAC1", "PLOD1")
GROUP_ORDERS <- list(
  stage_group  = c("I", "II", "III/IV"),
  t_group      = c("T1", "T2", "T3/T4"),
  gender_group = c("Female", "Male"),
  age_group    = c("<=60", ">60")
)
PRETTY <- c(stage_group = "AJCC Stage", t_group = "Pathologic T",
            gender_group = "Sex", age_group = "Age group")

df         <- fread(file.path(data_dir, "block17_tcga_clinical_risk_gene.tsv"))
risk_stats <- fread(file.path(data_dir, "block17_risk_feature_stats.tsv"))
gene_stats <- fread(file.path(data_dir, "block17_gene_feature_stats.tsv"))

fmt_p_one <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 1e-4) return(formatC(p, format = "e", digits = 1))
  formatC(p, format = "fg", digits = 3)
}
fmt_p <- function(p) vapply(p, fmt_p_one, character(1))

get_stat <- function(feat, stats_dt, gene = NULL) {
  if (!is.null(gene)) {
    r <- stats_dt[feature == feat & gene_symbol == gene]
  } else {
    r <- stats_dt[feature == feat]
  }
  if (nrow(r) == 0) return(list(p = NA_real_, fdr = NA_real_))
  list(p = as.numeric(r$p_value[1]), fdr = as.numeric(r$fdr[1]))
}

theme_clean <- theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 10.5),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.background = element_rect(fill = "#f1f5f9", color = NA))

pal_box <- c("#5b8bd9", "#62a87c", "#cf5a6a", "#e09f3e")

# ---------- Panel A: risk score by stage and T ----------
plot_risk_box <- function(feature) {
  ord <- intersect(GROUP_ORDERS[[feature]], df[[feature]])
  d <- df[get(feature) %in% ord, .(grp = factor(get(feature), levels = ord), val = scaled_risk)]
  d <- d[!is.na(val)]
  st <- get_stat(feature, risk_stats)
  ggplot(d, aes(x = grp, y = val, fill = grp)) +
    geom_boxplot(width = 0.55, outlier.shape = NA, color = "black", linewidth = 0.35, alpha = 0.85) +
    geom_jitter(width = 0.12, size = 0.6, color = "black", alpha = 0.35) +
    scale_fill_manual(values = pal_box) +
    labs(title = sprintf("%s  (p = %s, FDR = %s)", PRETTY[feature],
                         fmt_p(st$p), fmt_p(st$fdr)),
         x = NULL, y = "Scaled risk score") +
    theme_clean
}

panel_A <- function() {
  p1 <- plot_risk_box("stage_group")
  p2 <- plot_risk_box("t_group")
  plot_grid(p1, p2, ncol = 2, labels = NULL)
}

# ---------- Panel B: heatmap of median gene expression by stage ----------
panel_B <- function(feature = "stage_group") {
  ord <- intersect(GROUP_ORDERS[[feature]], df[[feature]])
  mat <- sapply(ord, function(g) sapply(GENES, function(gn) median(df[get(feature) == g][[gn]], na.rm = TRUE)))
  rownames(mat) <- GENES; colnames(mat) <- ord
  long <- as.data.table(as.table(mat))
  setnames(long, c("gene", "group", "value"))
  fdr_lbl <- sapply(GENES, function(gn) {
    s <- get_stat(feature, gene_stats, gene = gn)
    sprintf("FDR=%s", fmt_p(s$fdr))
  })
  ann_df <- data.table(gene = GENES, lab = fdr_lbl)
  rng <- max(abs(long$value), na.rm = TRUE)
  ggplot(long, aes(x = group, y = gene, fill = value)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.2f", value),
                  color = ifelse(abs(value) > 0.4, "white", "black")), size = 3.1) +
    geom_text(data = ann_df, aes(x = length(ord) + 0.65, y = gene, label = lab),
              inherit.aes = FALSE, hjust = 0, size = 2.8, color = "#334155") +
    scale_fill_gradient2(low = "#1f4e79", mid = "white", high = "#d7263d",
                         midpoint = 0, limits = c(-rng, rng), name = "Median scaled\nexpression") +
    scale_color_identity() +
    coord_cartesian(clip = "off") +
    labs(title = sprintf("B. Median scaled gene expression by %s", PRETTY[feature]),
         x = NULL, y = NULL) +
    theme_clean +
    theme(legend.position = "right",
          plot.margin = margin(8, 70, 8, 8))
}

# ---------- Panel C & D: gene boxplots by stage / T ----------
plot_gene_boxes <- function(feature) {
  ord <- intersect(GROUP_ORDERS[[feature]], df[[feature]])
  long <- melt(df[, c(feature, GENES), with = FALSE], id.vars = feature,
               measure.vars = GENES, variable.name = "gene", value.name = "value")
  setnames(long, feature, "grp")
  long <- long[grp %in% ord & !is.na(value)]
  long[, grp := factor(grp, levels = ord)]
  long[, gene := factor(gene, levels = GENES)]
  fdr_dt <- data.table(gene = factor(GENES, levels = GENES),
                       lab = sapply(GENES, function(gn) {
                         s <- get_stat(feature, gene_stats, gene = gn)
                         sprintf("FDR=%s", fmt_p(s$fdr))
                       }))
  ggplot(long, aes(x = grp, y = value, fill = grp)) +
    geom_boxplot(width = 0.6, outlier.shape = NA, color = "black", linewidth = 0.3, alpha = 0.85) +
    geom_jitter(width = 0.12, size = 0.4, color = "black", alpha = 0.3) +
    geom_text(data = fdr_dt, aes(x = 1, y = Inf, label = lab),
              inherit.aes = FALSE, hjust = -0.1, vjust = 1.4, size = 2.7, color = "#334155") +
    facet_wrap(~ gene, nrow = 1, scales = "free_y") +
    scale_fill_manual(values = pal_box) +
    labs(title = sprintf("Gene expression by %s", PRETTY[feature]),
         x = NULL, y = "Scaled expression") +
    theme_clean
}

# ---------- Panel E: -log10(FDR) bar for risk x features ----------
panel_E <- function() {
  feats <- c("stage_group", "t_group", "gender_group", "age_group")
  d <- data.table(feature = feats)
  d[, fdr := sapply(feats, function(f) get_stat(f, risk_stats)$fdr)]
  d[, neglog := ifelse(is.finite(fdr) & fdr > 0, -log10(fdr), 0)]
  d[, pretty := PRETTY[feature]]
  d[, col := ifelse(neglog > -log10(0.05), "#d7263d", "#888888")]
  d[, pretty := factor(pretty, levels = pretty[order(-neglog)])]
  ggplot(d, aes(x = pretty, y = neglog, fill = col)) +
    geom_col(width = 0.66, color = "black", linewidth = 0.3) +
    geom_hline(yintercept = -log10(0.05), color = "grey50", linetype = "dotted") +
    geom_text(aes(label = sprintf("FDR=%s", fmt_p(fdr))), vjust = -0.4, size = 2.9) +
    scale_fill_identity() +
    labs(title = "E. Risk-score association with clinical features",
         x = NULL, y = expression(-log[10](FDR))) +
    theme_clean
}

# ---------- Save individuals ----------
save_panel <- function(plt, name, w, h) {
  ggsave(file.path(fig_dir, paste0("Block17_panel_", name, ".png")),
         plt, width = w, height = h, dpi = 600, bg = "white")
  ggsave(file.path(fig_dir, paste0("Block17_panel_", name, ".pdf")),
         plt, width = w, height = h, bg = "white")
  message("  wrote Block17_panel_", name, ".png/pdf")
}

pA <- panel_A()
pB <- panel_B("stage_group")
pC <- plot_gene_boxes("stage_group")
pD <- plot_gene_boxes("t_group")
pE <- panel_E()

save_panel(pA, "A_risk_by_stage_T",         9.5, 4.5)
save_panel(pB, "B_gene_expr_stage_heatmap", 7.5, 4.0)
save_panel(pC, "C_gene_expr_by_stage",      12.0, 4.0)
save_panel(pD, "D_gene_expr_by_T",          12.0, 4.0)
save_panel(pE, "E_risk_clinical_fdr",       7.0, 4.5)

# ---------- Master figure: A + B + C + D + E ----------
top    <- plot_grid(pA, pB, ncol = 2, rel_widths = c(1.25, 1),
                    labels = c("A", "B"), label_size = 12)
mid    <- plot_grid(pC, labels = "C", label_size = 12)
botL   <- plot_grid(pD, labels = "D", label_size = 12)
botR   <- plot_grid(pE, labels = "E", label_size = 12)
bot    <- plot_grid(botL, botR, ncol = 2, rel_widths = c(1.6, 1))
master <- plot_grid(top, mid, bot, ncol = 1, rel_heights = c(1, 0.95, 1))
master <- ggdraw() +
  draw_label("Block 17 - Risk score & key genes vs clinical features",
             fontface = "bold", size = 14, x = 0.5, y = 0.99) +
  draw_plot(master, y = 0, height = 0.97)

ggsave(file.path(fig_dir, "Block17_master_clean.png"),
       master, width = 15, height = 14, dpi = 600, bg = "white")
ggsave(file.path(fig_dir, "Block17_master_clean.pdf"),
       master, width = 15, height = 14, bg = "white")
message("wrote Block17_master_clean.png/pdf")
message("Done.")
