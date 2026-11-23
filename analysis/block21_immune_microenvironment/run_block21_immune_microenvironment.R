options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(CIBERSORT)
  library(tidyestimate)
  library(limma)
  library(ggplot2)
  library(patchwork)
  library(scales)
})
# --- Locate the project root ---
find_project_root <- function(start_dir) {
  current <- normalizePath(start_dir, mustWork = TRUE)
  for (i in seq_len(8)) {
    if (dir.exists(file.path(current, "analysis")) && dir.exists(file.path(current, "data"))) {
      return(current)
    }
    parent <- dirname(current)
    if (identical(parent, current)) break
    current <- parent
  }
  stop("Could not locate project root from: ", start_dir)
}
script_file <- grep("^--file=", commandArgs(FALSE), value = TRUE)
start_dir <- if (length(script_file) == 1) dirname(sub("^--file=", "", script_file)) else getwd()
project_root <- find_project_root(start_dir)
setwd(project_root)


set.seed(20260501)

out_dir <- file.path(project_root, "results", "block21_immune_microenvironment")
fig_dir <- file.path(out_dir, "figures")
data_dir <- file.path(out_dir, "data")
code_dir <- file.path(out_dir, "code")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(code_dir, recursive = TRUE, showWarnings = FALSE)
unlink(list.files(data_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE, force = TRUE)
unlink(list.files(fig_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE, force = TRUE)

expr_path <- file.path(project_root, "data", "tcga_lihc", "processed", "expr_tpm.tsv")
risk_path <- file.path(project_root, "results", "block15_101_machine_learning", "data", "block15_tcga_risk_scores.tsv")
feature_path <- file.path(project_root, "results", "block15_101_machine_learning", "data", "block15_final_model_features.tsv")

risk_palette <- c("High" = "#56B4E9", "Low" = "#E69F00")
risk_strip_palette <- c("High" = "#ef0000", "Low" = "#00b400")
estimate_palette <- c("High" = "#b57a2a", "Low" = "#0f7f78")

safe_short <- function(x, width = 32) {
  x <- gsub("_", " ", x, fixed = TRUE)
  x <- gsub("\\s+", " ", x)
  x <- trimws(x)
  ifelse(nchar(x) > width, paste0(substr(x, 1, width - 3), "..."), x)
}

star_label <- function(p) {
  ifelse(
    is.na(p), "",
    ifelse(p < 0.001, "***",
      ifelse(p < 0.01, "**",
        ifelse(p < 0.05, "*", "ns")
      )
    )
  )
}

star_label_sig <- function(p) {
  ifelse(is.na(p) | p >= 0.05, "", star_label(p))
}

prepare_expr <- function(expr_df) {
  expr_df <- expr_df[expr_df$gene_name != "" & !duplicated(expr_df$gene_name), ]
  rownames(expr_df) <- expr_df$gene_name
  expr_mat <- as.matrix(expr_df[, setdiff(colnames(expr_df), c("gene_id", "gene_name", "gene_type")), drop = FALSE])
  storage.mode(expr_mat) <- "numeric"
  expr_mat
}

expr_df <- read.delim(expr_path, check.names = FALSE)
risk_df <- read.delim(risk_path, check.names = FALSE)
feature_df <- read.delim(feature_path, check.names = FALSE)

feature_genes <- unique(feature_df$gene_symbol)
expr_all <- prepare_expr(expr_df)
sample_ids <- intersect(risk_df$sample_id, colnames(expr_all))
risk_df <- risk_df[match(sample_ids, risk_df$sample_id), ]
expr_mat <- log2(expr_all[, sample_ids, drop = FALSE] + 1)
storage.mode(expr_mat) <- "numeric"

lm22_path <- system.file("extdata", "LM22.txt", package = "CIBERSORT")
if (!file.exists(lm22_path)) {
  stop("CIBERSORT package is installed, but LM22.txt was not found.")
}
file.copy(lm22_path, file.path(data_dir, "block21_LM22_signature_matrix.txt"), overwrite = TRUE)

expr_cibersort <- expr_all[, sample_ids, drop = FALSE]
expr_cibersort <- expr_cibersort[rowSums(expr_cibersort, na.rm = TRUE) > 0, , drop = FALSE]
storage.mode(expr_cibersort) <- "numeric"

enableParallel(nThreads = max(2, parallel::detectCores() - 2), verbose = FALSE)
cibersort_res <- cibersort(
  sig_matrix = lm22_path,
  mixture_file = expr_cibersort,
  perm = 100,
  QN = FALSE
)
cibersort_res <- as.data.frame(cibersort_res, check.names = FALSE)
cibersort_res$sample_id <- rownames(cibersort_res)
ciber_meta_cols <- c("P-value", "Correlation", "RMSE", "sample_id")
ciber_cell_cols <- setdiff(colnames(cibersort_res), ciber_meta_cols)
write.table(cibersort_res[, c("sample_id", ciber_cell_cols, "P-value", "Correlation", "RMSE")],
            file.path(data_dir, "block21_cibersort_lm22_fractions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

immune_scores <- t(as.matrix(cibersort_res[risk_df$sample_id, ciber_cell_cols, drop = FALSE]))
storage.mode(immune_scores) <- "numeric"
write.table(cbind(cell_type = rownames(immune_scores), as.data.frame(immune_scores, check.names = FALSE)),
            file.path(data_dir, "block21_cibersort_lm22_fraction_matrix.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

composition <- immune_scores
write.table(cbind(cell_type = rownames(composition), as.data.frame(composition, check.names = FALSE)),
            file.path(data_dir, "block21_relative_immune_composition.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

composition_palette <- setNames(
  hcl.colors(nrow(immune_scores), palette = "Spectral", alpha = 0.95),
  rownames(immune_scores)
)

long_scores <- data.frame(
  signature = rep(rownames(immune_scores), times = ncol(immune_scores)),
  sample_id = rep(colnames(immune_scores), each = nrow(immune_scores)),
  score = as.numeric(immune_scores),
  stringsAsFactors = FALSE
)
long_scores <- merge(long_scores, risk_df[, c("sample_id", "risk_group", "risk_score", feature_genes)], by = "sample_id", sort = FALSE)

immune_diff <- do.call(
  rbind,
  lapply(rownames(immune_scores), function(sig) {
    sub <- long_scores[long_scores$signature == sig, ]
    wt <- wilcox.test(score ~ risk_group, data = sub)
    data.frame(
      signature = sig,
      median_low = median(sub$score[sub$risk_group == "Low"], na.rm = TRUE),
      median_high = median(sub$score[sub$risk_group == "High"], na.rm = TRUE),
      diff = median(sub$score[sub$risk_group == "High"], na.rm = TRUE) - median(sub$score[sub$risk_group == "Low"], na.rm = TRUE),
      p_value = wt$p.value,
      stringsAsFactors = FALSE
    )
  })
)
immune_diff$fdr <- p.adjust(immune_diff$p_value, method = "BH")
immune_diff$label <- safe_short(immune_diff$signature, width = 26)
immune_diff$direction <- ifelse(immune_diff$diff > 0, "High risk", "Low risk")
immune_diff <- immune_diff[order(immune_diff$p_value), ]
write.table(immune_diff, file.path(data_dir, "block21_cibersort_cell_diff.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

sig_cells <- immune_diff$signature[immune_diff$p_value < 0.05]
if (length(sig_cells) < 6) {
  sig_cells <- head(immune_diff$signature, min(8, nrow(immune_diff)))
}
diff_cells_for_plot <- sig_cells

cor_df <- do.call(
  rbind,
  lapply(sig_cells, function(sig) {
    sig_score <- as.numeric(immune_scores[sig, risk_df$sample_id])
    do.call(
      rbind,
      lapply(feature_genes, function(gene) {
        gene_vec <- as.numeric(risk_df[[gene]])
        ct <- suppressWarnings(cor.test(gene_vec, sig_score, method = "spearman"))
        data.frame(
          signature = sig,
          gene_symbol = gene,
          rho = unname(ct$estimate),
          p_value = ct$p.value,
          stringsAsFactors = FALSE
        )
      })
    )
  })
)
cor_df$fdr <- p.adjust(cor_df$p_value, method = "BH")
cor_df$signature_label <- safe_short(cor_df$signature, width = 24)
write.table(cor_df, file.path(data_dir, "block21_gene_cibersort_cell_correlations.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

expr_est <- as.data.frame(expr_mat[, risk_df$sample_id, drop = FALSE])
common <- filter_common_genes(expr_est, id = "hgnc_symbol", tidy = FALSE, tell_missing = FALSE)
estimate_df <- estimate_score(common, is_affymetrix = FALSE)
estimate_df$tumor_purity <- cos(0.6049872018 + 0.0001467884 * estimate_df$estimate)
estimate_df$sample_id <- substr(estimate_df$sample, 1, 16)
estimate_df <- merge(
  risk_df[, c("sample_id", "risk_group", "risk_score")],
  estimate_df[, c("sample_id", "stromal", "immune", "estimate", "tumor_purity")],
  by = "sample_id",
  sort = FALSE
)
write.table(estimate_df, file.path(data_dir, "block21_estimate_scores_by_sample.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

estimate_long <- rbind(
  data.frame(sample_id = estimate_df$sample_id, risk_group = estimate_df$risk_group, metric = "Immune score", score = estimate_df$immune, stringsAsFactors = FALSE),
  data.frame(sample_id = estimate_df$sample_id, risk_group = estimate_df$risk_group, metric = "Stromal score", score = estimate_df$stromal, stringsAsFactors = FALSE),
  data.frame(sample_id = estimate_df$sample_id, risk_group = estimate_df$risk_group, metric = "ESTIMATE score", score = estimate_df$estimate, stringsAsFactors = FALSE),
  data.frame(sample_id = estimate_df$sample_id, risk_group = estimate_df$risk_group, metric = "Tumor purity", score = estimate_df$tumor_purity, stringsAsFactors = FALSE)
)
estimate_stats <- do.call(
  rbind,
  lapply(split(estimate_long, estimate_long$metric), function(df) {
    wt <- wilcox.test(score ~ risk_group, data = df)
    data.frame(
      metric = unique(df$metric),
      median_low = median(df$score[df$risk_group == "Low"], na.rm = TRUE),
      median_high = median(df$score[df$risk_group == "High"], na.rm = TRUE),
      p_value = wt$p.value,
      stringsAsFactors = FALSE
    )
  })
)
estimate_stats$fdr <- p.adjust(estimate_stats$p_value, method = "BH")
write.table(estimate_stats, file.path(data_dir, "block21_estimate_score_stats.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

ord <- order(risk_df$risk_score, decreasing = FALSE)
ordered_samples <- risk_df$sample_id[ord]
comp_long <- data.frame(
  signature = rep(rownames(composition), times = ncol(composition)),
  sample_id = rep(colnames(composition), each = nrow(composition)),
  abundance = as.numeric(composition),
  stringsAsFactors = FALSE
)
comp_long$sample_id <- factor(comp_long$sample_id, levels = ordered_samples)
comp_long$signature <- factor(comp_long$signature, levels = names(sort(rowMeans(composition), decreasing = TRUE)))

p_comp <- ggplot(comp_long, aes(x = sample_id, y = abundance, fill = signature)) +
  geom_col(width = 1) +
  scale_fill_manual(values = composition_palette, guide = guide_legend(ncol = 2)) +
  labs(
    title = "Immune-cell infiltration composition",
    subtitle = "Samples ordered by risk score; CIBERSORT LM22 fractions from TCGA-LIHC TPM",
    x = NULL,
    y = "CIBERSORT fraction"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 13.5, colour = "#111827"),
    plot.subtitle = element_text(size = 8.8, colour = "#64748b"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 9.5, colour = "#334155"),
    legend.position = "right",
    legend.key.size = unit(0.34, "cm"),
    legend.title = element_blank(),
    legend.text = element_text(size = 7.2),
    plot.margin = margin(12, 10, 2, 12)
  )

risk_strip <- data.frame(sample_id = factor(ordered_samples, levels = ordered_samples), risk_group = risk_df$risk_group[ord], y = "Risk group")
p_strip <- ggplot(risk_strip, aes(x = sample_id, y = y, fill = risk_group)) +
  geom_tile() +
  scale_fill_manual(values = risk_strip_palette) +
  labs(x = NULL, y = NULL) +
  theme_void(base_size = 10) +
  theme(
    legend.position = "none",
    plot.margin = margin(0, 10, 10, 12)
  )

composition_block <- p_comp / p_strip + plot_layout(heights = c(9, 0.9))
ggsave(file.path(fig_dir, "Block21A_immune_composition.png"), composition_block, width = 8.2, height = 6.0, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block21A_immune_composition.pdf"), composition_block, width = 8.2, height = 6.0, bg = "white")
ggsave(file.path(fig_dir, "Block21_panel_A_immune_composition.png"), composition_block, width = 8.2, height = 6.0, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block21_panel_A_immune_composition.pdf"), composition_block, width = 8.2, height = 6.0, bg = "white")

box_df <- long_scores
box_order <- immune_diff$signature[order(immune_diff$p_value, decreasing = FALSE)]
box_df$label <- factor(safe_short(box_df$signature, width = 24), levels = safe_short(box_order, width = 24))
ann_df <- merge(
  aggregate(score ~ signature, data = box_df, function(x) max(x, na.rm = TRUE)),
  immune_diff[, c("signature", "p_value")],
  by = "signature"
)
ann_df$label <- factor(safe_short(ann_df$signature, width = 24), levels = levels(box_df$label))
ann_df$y <- ann_df$score + 0.08 * diff(range(box_df$score, na.rm = TRUE))
ann_df$star <- star_label_sig(ann_df$p_value)

p_box <- ggplot(box_df, aes(x = label, y = score, fill = risk_group)) +
  geom_boxplot(width = 0.66, outlier.shape = NA, alpha = 0.92, position = position_dodge(width = 0.72)) +
  scale_fill_manual(values = risk_palette) +
  geom_text(data = ann_df, aes(x = label, y = y, label = star), inherit.aes = FALSE, size = 2.7, colour = "#111827") +
  labs(
    title = "Differential CIBERSORT immune-cell fractions between risk groups",
    subtitle = "Wilcoxon test; stars mark P < 0.05",
    x = NULL,
    y = "CIBERSORT fraction"
  ) +
  theme_bw(base_size = 10.5) +
  theme(
    plot.title = element_text(face = "bold", size = 13.5, colour = "#111827"),
    plot.subtitle = element_text(size = 8.8, colour = "#64748b"),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7.4, colour = "#334155"),
    axis.text.y = element_text(size = 8.5, colour = "#334155"),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.title = element_blank(),
    legend.text = element_text(size = 8)
  )
ggsave(file.path(fig_dir, "Block21B_immune_difference_boxplots.png"), p_box, width = 10.4, height = 6.0, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block21B_immune_difference_boxplots.pdf"), p_box, width = 10.4, height = 6.0, bg = "white")
ggsave(file.path(fig_dir, "Block21_panel_B_immune_difference_boxplots.png"), p_box, width = 10.4, height = 6.0, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block21_panel_B_immune_difference_boxplots.pdf"), p_box, width = 10.4, height = 6.0, bg = "white")

cor_df$gene_symbol <- factor(cor_df$gene_symbol, levels = feature_genes)
sig_order <- unique(immune_diff$signature[immune_diff$signature %in% cor_df$signature])
cor_df$signature_label <- factor(safe_short(cor_df$signature, width = 24), levels = rev(safe_short(sig_order, width = 24)))

p_cor <- ggplot(cor_df, aes(x = rho, y = signature_label)) +
  geom_vline(xintercept = 0, colour = "#9ca3af", linewidth = 0.45) +
  geom_segment(aes(x = 0, xend = rho, yend = signature_label), colour = "#1f2937", linewidth = 0.42) +
  geom_point(aes(size = abs(rho), colour = p_value), alpha = 0.95) +
  scale_colour_gradient(low = "#52b65f", high = "#b45ac9", name = "p.value", trans = "reverse") +
  scale_size_continuous(range = c(2.2, 6.4), name = "abs(cor)") +
  facet_wrap(~gene_symbol, nrow = 1) +
  labs(
    title = "Prognostic genes versus differential immune cells",
    subtitle = "Spearman correlation; lollipop length shows correlation coefficient",
    x = "Spearman correlation",
    y = NULL
  ) +
  theme_bw(base_size = 10.5) +
  theme(
    plot.title = element_text(face = "bold", size = 13.5, colour = "#111827"),
    plot.subtitle = element_text(size = 8.8, colour = "#64748b"),
    axis.text.x = element_text(size = 8.6, colour = "#334155"),
    axis.text.y = element_text(size = 8.8, colour = "#334155"),
    strip.text = element_text(face = "bold", size = 10),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 9.5, face = "bold"),
    legend.text = element_text(size = 8.8)
  )
ggsave(file.path(fig_dir, "Block21C_gene_immune_correlations.png"), p_cor, width = 17.0, height = 5.8, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block21C_gene_immune_correlations.pdf"), p_cor, width = 17.0, height = 5.8, bg = "white")
ggsave(file.path(fig_dir, "Block21_panel_C_gene_immune_correlations.png"), p_cor, width = 17.0, height = 5.8, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block21_panel_C_gene_immune_correlations.pdf"), p_cor, width = 17.0, height = 5.8, bg = "white")

est_ann <- merge(
  aggregate(score ~ metric, data = estimate_long, function(x) max(x, na.rm = TRUE)),
  estimate_stats[, c("metric", "p_value")],
  by = "metric"
)
est_ranges <- do.call(
  rbind,
  lapply(split(estimate_long$score, estimate_long$metric), function(x) {
    data.frame(y_range = diff(range(x, na.rm = TRUE)), stringsAsFactors = FALSE)
  })
)
est_ranges$metric <- rownames(est_ranges)
rownames(est_ranges) <- NULL
est_ann <- merge(est_ann, est_ranges, by = "metric", sort = FALSE)
est_ann$y <- est_ann$score + 0.08 * est_ann$y_range
est_ann$star <- star_label(est_ann$p_value)

p_est <- ggplot(estimate_long, aes(x = risk_group, y = score, fill = risk_group)) +
  geom_violin(width = 0.9, alpha = 0.92, colour = NA) +
  geom_boxplot(width = 0.18, outlier.shape = NA, fill = "white", colour = "#374151", linewidth = 0.4) +
  facet_wrap(~metric, scales = "free_y", nrow = 1) +
  geom_text(data = est_ann, aes(x = 1.5, y = y, label = star), inherit.aes = FALSE, size = 3.4, colour = "#111827") +
  scale_fill_manual(values = estimate_palette) +
  labs(
    title = "ESTIMATE-derived tumor microenvironment scores",
    subtitle = "High-risk versus low-risk tumors",
    x = NULL,
    y = "Score"
  ) +
  theme_classic(base_size = 10.5) +
  theme(
    plot.title = element_text(face = "bold", size = 13.5, colour = "#111827"),
    plot.subtitle = element_text(size = 8.8, colour = "#64748b"),
    axis.text.x = element_text(size = 9, colour = "#334155"),
    axis.text.y = element_text(size = 9.2, colour = "#334155"),
    strip.text = element_text(face = "bold", size = 10.2),
    panel.grid.minor = element_blank(),
    legend.position = "none"
  )
ggsave(file.path(fig_dir, "Block21D_estimate_scores.png"), p_est, width = 13.8, height = 5.2, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block21D_estimate_scores.pdf"), p_est, width = 13.8, height = 5.2, bg = "white")
ggsave(file.path(fig_dir, "Block21_panel_D_estimate_scores.png"), p_est, width = 13.8, height = 5.2, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block21_panel_D_estimate_scores.pdf"), p_est, width = 13.8, height = 5.2, bg = "white")

final_plot <- (composition_block | p_box) / p_cor / p_est +
  plot_layout(heights = c(1.05, 0.72, 0.72), widths = c(0.96, 1.18))

ggsave(file.path(fig_dir, "Block21_immune_microenvironment_master_figure.png"), final_plot, width = 18.2, height = 14.2, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block21_immune_microenvironment_master_figure.pdf"), final_plot, width = 18.2, height = 14.2, bg = "white")
file.copy(file.path(fig_dir, "Block21_immune_microenvironment_master_figure.png"), file.path(fig_dir, "Block21_master_clean.png"), overwrite = TRUE)
file.copy(file.path(fig_dir, "Block21_immune_microenvironment_master_figure.pdf"), file.path(fig_dir, "Block21_master_clean.pdf"), overwrite = TRUE)

writeLines(
  c(
    paste0("n_samples = ", ncol(expr_mat)),
    paste0("risk_group_counts = ", paste(names(table(risk_df$risk_group)), table(risk_df$risk_group), sep = ":", collapse = ",")),
    paste0("n_cibersort_lm22_cell_types = ", nrow(immune_scores)),
    "immune_infiltration_algorithm = CIBERSORT LM22 via Moonerss/CIBERSORT package; perm=100; QN=FALSE for RNA-seq TPM input",
    paste0("significant_cibersort_cell_types_p_lt_0.05 = ", paste(sig_cells, collapse = ",")),
    paste0("estimate_metrics_significant = ", paste(estimate_stats$metric[estimate_stats$p_value < 0.05], collapse = ",")),
    paste0("top_positive_correlation = ", cor_df$gene_symbol[which.max(cor_df$rho)], ":", cor_df$signature[which.max(cor_df$rho)], " rho=", signif(max(cor_df$rho), 3)),
    paste0("top_negative_correlation = ", cor_df$gene_symbol[which.min(cor_df$rho)], ":", cor_df$signature[which.min(cor_df$rho)], " rho=", signif(min(cor_df$rho), 3)),
    "master_figure = figures/Block21_immune_microenvironment_master_figure.png",
    "individual_panels = Block21_panel_A_immune_composition.png; Block21_panel_B_immune_difference_boxplots.png; Block21_panel_C_gene_immune_correlations.png; Block21_panel_D_estimate_scores.png"
  ),
  con = file.path(out_dir, "summary.txt")
)

readme_lines <- c(
  "# Block 21: immune microenvironment",
  "",
  "Method implemented:",
  "- CIBERSORT LM22 was used to estimate immune-cell fractions in TCGA-LIHC tumors using Block 15 high- and low-risk groups.",
  "- Immune-cell fractions were compared between risk groups, and P < 0.05 cell types were used for Spearman correlation with Block 15 prognostic genes.",
  "- ESTIMATE/tidyestimate was used to calculate stromal score, immune score, ESTIMATE score, and tumor purity for high- versus low-risk tumors.",
  "",
  paste0("Risk group counts: ", paste(names(table(risk_df$risk_group)), table(risk_df$risk_group), sep = ":", collapse = ", ")),
  paste0("Significant CIBERSORT cells by P < 0.05: ", paste(sig_cells, collapse = ", ")),
  paste0("Significant ESTIMATE metrics by P < 0.05: ", paste(estimate_stats$metric[estimate_stats$p_value < 0.05], collapse = ", ")),
  "",
  "Main outputs:",
  "- `figures/Block21_immune_microenvironment_master_figure.png`",
  "- `figures/Block21_panel_A_immune_composition.png`",
  "- `figures/Block21_panel_B_immune_difference_boxplots.png`",
  "- `figures/Block21_panel_C_gene_immune_correlations.png`",
  "- `figures/Block21_panel_D_estimate_scores.png`",
  "- `data/block21_cibersort_cell_diff.tsv`",
  "- `data/block21_gene_cibersort_cell_correlations.tsv`",
  "- `data/block21_estimate_score_stats.tsv`"
)
writeLines(readme_lines, con = file.path(out_dir, "README.md"))

file.copy(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), mustWork = TRUE),
          file.path(code_dir, "run_block21_immune_microenvironment.R"),
          overwrite = TRUE)
