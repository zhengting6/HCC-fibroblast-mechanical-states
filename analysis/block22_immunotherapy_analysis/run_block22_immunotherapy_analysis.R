options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(GSVA)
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

out_dir <- file.path(project_root, "results", "block22_immunotherapy_analysis")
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
tip_signature_url <- "http://biocc.hrbmu.edu.cn/TIP/download/signature%20annotation.txt"
tip_signature_path <- file.path(project_root, "external", "TIP_signature_annotation.txt")

checkpoint_genes <- c(
  "CD274", "PDCD1", "PDCD1LG2", "CTLA4", "HAVCR2", "TIGIT", "LAG3", "IDO1",
  "SIGLEC15", "VSIR", "BTLA", "CD276", "ICOS", "ICOSLG", "TNFRSF9", "TNFRSF18",
  "CD80", "CD86", "CD70", "CD27", "CD28", "TNFSF4", "TNFRSF4", "TMIGD2", "VTCN1"
)

cycle_display <- c(
  `1` = "1 Release antigens",
  `2` = "2 Antigen presentation",
  `3` = "3 Priming/activation",
  `4` = "4 Trafficking",
  `5` = "5 Infiltration",
  `6` = "6 Recognition",
  `7` = "7 Killing"
)

risk_palette <- c("Low" = "#2f7f95", "High" = "#d36b5c")
effect_palette <- c("Higher in high risk" = "#c65d4b", "Higher in low risk" = "#3c8dad")

safe_short <- function(x, width = 28) {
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

prepare_expr <- function(expr_df) {
  expr_df <- expr_df[expr_df$gene_name != "" & !duplicated(expr_df$gene_name), ]
  rownames(expr_df) <- expr_df$gene_name
  expr_mat <- as.matrix(expr_df[, setdiff(colnames(expr_df), c("gene_id", "gene_name", "gene_type")), drop = FALSE])
  storage.mode(expr_mat) <- "numeric"
  expr_mat
}

download_tip_signature_if_needed <- function(path, url) {
  if (file.exists(path)) {
    return(path)
  }
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  ok <- tryCatch({
    download.file(url, destfile = path, mode = "wb", quiet = TRUE)
    TRUE
  }, error = function(e) FALSE)
  if (!ok || !file.exists(path)) {
    stop("TIP signature annotation file is not available locally and could not be downloaded from: ", url)
  }
  path
}

normalize_tip_symbols <- function(x) {
  alias <- c(
    "HLAA" = "HLA-A",
    "HLAB" = "HLA-B",
    "HLAC" = "HLA-C",
    "HLADRA" = "HLA-DRA",
    "HLADRB1" = "HLA-DRB1",
    "HLADPA1" = "HLA-DPA1",
    "HLADPB1" = "HLA-DPB1",
    "HLADQA1" = "HLA-DQA1",
    "HLADQB1" = "HLA-DQB1"
  )
  y <- toupper(trimws(x))
  y[y %in% names(alias)] <- alias[y[y %in% names(alias)]]
  y
}

score_ssgsea_sets <- function(expr_matrix, gene_sets, min_genes = 1) {
  gene_sets <- lapply(gene_sets, function(gs) intersect(unique(gs), rownames(expr_matrix)))
  gene_sets <- gene_sets[vapply(gene_sets, length, integer(1)) >= min_genes]
  if (length(gene_sets) == 0) {
    stop("No gene sets retained after filtering.")
  }
  ssgsea_param <- ssgseaParam(
    exprData = expr_matrix,
    geneSets = gene_sets,
    minSize = min_genes,
    maxSize = 500,
    normalize = TRUE,
    verbose = FALSE
  )
  score_mat <- gsva(ssgsea_param, verbose = FALSE)
  score_mat <- as.matrix(score_mat)
  storage.mode(score_mat) <- "numeric"
  score_mat
}

build_tip_step_scores <- function(expr_matrix, signature_file) {
  tip_tbl <- read.delim(signature_file, check.names = FALSE)
  names(tip_tbl) <- c("gene_symbol", "step", "direction", "immune_cell_type")
  tip_tbl$gene_symbol <- normalize_tip_symbols(tip_tbl$gene_symbol)
  tip_tbl$step <- as.character(tip_tbl$step)
  tip_tbl$direction <- tolower(tip_tbl$direction)
  tip_tbl$present <- tip_tbl$gene_symbol %in% rownames(expr_matrix)

  write.table(tip_tbl, file.path(data_dir, "block22_tip_signature_annotation_used.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  signed_sets <- split(tip_tbl$gene_symbol[tip_tbl$present], paste(tip_tbl$step[tip_tbl$present], tip_tbl$direction[tip_tbl$present], sep = "__"))
  signed_scores <- score_ssgsea_sets(expr_matrix, signed_sets, min_genes = 1)

  steps <- as.character(1:7)
  step_scores <- do.call(
    rbind,
    lapply(steps, function(step) {
      pos_name <- paste(step, "positive", sep = "__")
      neg_name <- paste(step, "negative", sep = "__")
      pos <- if (pos_name %in% rownames(signed_scores)) signed_scores[pos_name, ] else rep(0, ncol(expr_matrix))
      neg <- if (neg_name %in% rownames(signed_scores)) signed_scores[neg_name, ] else rep(0, ncol(expr_matrix))
      pos - neg
    })
  )
  rownames(step_scores) <- steps
  colnames(step_scores) <- colnames(expr_matrix)
  list(annotation = tip_tbl, signed_scores = signed_scores, step_scores = step_scores)
}

expr_df <- read.delim(expr_path, check.names = FALSE)
risk_df <- read.delim(risk_path, check.names = FALSE)
risk_df$risk_group <- factor(risk_df$risk_group, levels = c("Low", "High"))

expr_all <- prepare_expr(expr_df)
sample_ids <- intersect(risk_df$sample_id, colnames(expr_all))
risk_df <- risk_df[match(sample_ids, risk_df$sample_id), ]
expr_mat <- log2(expr_all[, sample_ids, drop = FALSE] + 1)
storage.mode(expr_mat) <- "numeric"

checkpoint_genes <- intersect(checkpoint_genes, rownames(expr_mat))
if (length(checkpoint_genes) < 8) {
  stop("Too few checkpoint genes found in expression matrix.")
}

checkpoint_tbl <- data.frame(gene_symbol = checkpoint_genes, stringsAsFactors = FALSE)
write.table(checkpoint_tbl, file.path(data_dir, "block22_checkpoint_gene_panel.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

checkpoint_long <- do.call(
  rbind,
  lapply(checkpoint_genes, function(gene) {
    data.frame(
      sample_id = sample_ids,
      gene_symbol = gene,
      expression = as.numeric(expr_mat[gene, sample_ids]),
      stringsAsFactors = FALSE
    )
  })
)
checkpoint_long <- merge(
  checkpoint_long,
  risk_df[, c("sample_id", "risk_group", "risk_score")],
  by = "sample_id",
  sort = FALSE
)
write.table(checkpoint_long, file.path(data_dir, "block22_checkpoint_expression_long.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

checkpoint_stats <- do.call(
  rbind,
  lapply(checkpoint_genes, function(gene) {
    sub <- checkpoint_long[checkpoint_long$gene_symbol == gene, ]
    vals_low <- sub$expression[sub$risk_group == "Low"]
    vals_high <- sub$expression[sub$risk_group == "High"]
    wt <- wilcox.test(vals_high, vals_low)
    data.frame(
      gene_symbol = gene,
      median_low = median(vals_low, na.rm = TRUE),
      median_high = median(vals_high, na.rm = TRUE),
      diff = median(vals_high, na.rm = TRUE) - median(vals_low, na.rm = TRUE),
      p_value = wt$p.value,
      stringsAsFactors = FALSE
    )
  })
)
checkpoint_stats$fdr <- p.adjust(checkpoint_stats$p_value, method = "BH")
checkpoint_stats$direction <- ifelse(checkpoint_stats$diff >= 0, "Higher in high risk", "Higher in low risk")
checkpoint_stats$star <- star_label(checkpoint_stats$fdr)
checkpoint_stats <- checkpoint_stats[order(checkpoint_stats$p_value, -abs(checkpoint_stats$diff)), ]
write.table(checkpoint_stats, file.path(data_dir, "block22_checkpoint_differential_stats.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

differential_checkpoints <- checkpoint_stats$gene_symbol[checkpoint_stats$p_value < 0.05]
plot_checkpoints <- differential_checkpoints
if (length(plot_checkpoints) == 0) {
  plot_checkpoints <- head(checkpoint_stats$gene_symbol, min(12, nrow(checkpoint_stats)))
}
selected_checkpoints <- checkpoint_stats[match(plot_checkpoints, checkpoint_stats$gene_symbol), , drop = FALSE]
selected_checkpoints <- selected_checkpoints[order(selected_checkpoints$diff, decreasing = TRUE), ]
write.table(selected_checkpoints, file.path(data_dir, "block22_selected_checkpoint_panel.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cor_checkpoints <- differential_checkpoints
if (length(cor_checkpoints) == 0) {
  cor_checkpoints <- selected_checkpoints$gene_symbol
}
cor_df <- do.call(
  rbind,
  lapply(cor_checkpoints, function(gene) {
    sub <- checkpoint_long[checkpoint_long$gene_symbol == gene, ]
    y <- sub$expression[match(sample_ids, sub$sample_id)]
    ct <- suppressWarnings(cor.test(as.numeric(risk_df$risk_score), y, method = "spearman"))
    data.frame(
      checkpoint_gene = gene,
      rho = unname(ct$estimate),
      p_value = ct$p.value,
      stringsAsFactors = FALSE
    )
  })
)
cor_df$fdr <- p.adjust(cor_df$p_value, method = "BH")
cor_df$star <- star_label(cor_df$fdr)
cor_df$label <- paste0(sprintf("%.2f", cor_df$rho), cor_df$star)
write.table(cor_df, file.path(data_dir, "block22_differential_checkpoint_risk_score_spearman.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

tip_signature_file <- download_tip_signature_if_needed(tip_signature_path, tip_signature_url)
tip_scores <- build_tip_step_scores(expr_mat, tip_signature_file)
cycle_scores <- tip_scores$step_scores
write.table(
  cbind(step = rownames(cycle_scores), step_label = unname(cycle_display[rownames(cycle_scores)]), as.data.frame(cycle_scores, check.names = FALSE)),
  file.path(data_dir, "block22_tip_7step_cancer_immunity_cycle_scores.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cycle_long <- data.frame(
  step = rep(rownames(cycle_scores), times = ncol(cycle_scores)),
  sample_id = rep(colnames(cycle_scores), each = nrow(cycle_scores)),
  score = as.numeric(cycle_scores),
  stringsAsFactors = FALSE
)
cycle_long <- merge(cycle_long, risk_df[, c("sample_id", "risk_group", "risk_score")], by = "sample_id", sort = FALSE)

cycle_stats <- do.call(
  rbind,
  lapply(rownames(cycle_scores), function(step) {
    sub <- cycle_long[cycle_long$step == step, ]
    vals_low <- sub$score[sub$risk_group == "Low"]
    vals_high <- sub$score[sub$risk_group == "High"]
    wt <- wilcox.test(vals_high, vals_low)
    data.frame(
      step = step,
      median_low = median(vals_low, na.rm = TRUE),
      median_high = median(vals_high, na.rm = TRUE),
      diff = median(vals_high, na.rm = TRUE) - median(vals_low, na.rm = TRUE),
      p_value = wt$p.value,
      stringsAsFactors = FALSE
    )
  })
)
cycle_stats$fdr <- p.adjust(cycle_stats$p_value, method = "BH")
cycle_stats$direction <- ifelse(cycle_stats$diff >= 0, "Higher in high risk", "Higher in low risk")
cycle_stats$star <- star_label(cycle_stats$fdr)
cycle_stats$step_label <- safe_short(cycle_stats$step, width = 24)
cycle_stats$step_display <- unname(cycle_display[cycle_stats$step])
write.table(cycle_stats, file.path(data_dir, "block22_tip_7step_cancer_immunity_cycle_stats.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

box_dat <- checkpoint_long[checkpoint_long$gene_symbol %in% selected_checkpoints$gene_symbol, ]
box_dat$gene_symbol <- factor(box_dat$gene_symbol, levels = selected_checkpoints$gene_symbol)
selected_checkpoints$facet_y <- vapply(selected_checkpoints$gene_symbol, function(gene) {
  max(box_dat$expression[box_dat$gene_symbol == gene], na.rm = TRUE) * 1.08
}, numeric(1))
selected_checkpoints$gene_symbol <- factor(selected_checkpoints$gene_symbol, levels = selected_checkpoints$gene_symbol)

p_box <- ggplot(box_dat, aes(x = risk_group, y = expression, fill = risk_group)) +
  geom_violin(width = 0.92, alpha = 0.18, color = NA, trim = TRUE) +
  geom_boxplot(width = 0.36, outlier.shape = NA, linewidth = 0.45, alpha = 0.95) +
  geom_jitter(width = 0.1, size = 0.28, alpha = 0.14, color = "#222222") +
  facet_wrap(~ gene_symbol, scales = "free_y", ncol = 6) +
  geom_text(
    data = selected_checkpoints,
    aes(x = 1.5, y = facet_y, label = star),
    inherit.aes = FALSE,
    size = 4.2,
    fontface = "bold"
  ) +
  scale_fill_manual(values = risk_palette) +
  labs(
    title = "Immune checkpoint landscape across block15 risk groups",
    subtitle = "All checkpoints with High vs Low Wilcoxon P < 0.05",
    x = NULL,
    y = "log2(TPM + 1)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 18),
    plot.subtitle = element_text(size = 11, color = "#555555"),
    strip.text = element_text(face = "bold", size = 9.5),
    strip.background = element_rect(fill = "#f2eee7", color = "#c8c1b8", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "top",
    legend.title = element_blank(),
    axis.text.x = element_text(face = "bold")
  )

p_effect <- ggplot(selected_checkpoints, aes(x = diff, y = reorder(gene_symbol, diff), color = direction)) +
  geom_vline(xintercept = 0, color = "#8f8f8f", linewidth = 0.55, linetype = "dashed") +
  geom_segment(aes(x = 0, xend = diff, yend = gene_symbol), linewidth = 1.1, alpha = 0.9) +
  geom_point(aes(size = -log10(p_value)), alpha = 0.95) +
  scale_color_manual(values = effect_palette) +
  scale_size_continuous(range = c(3, 8)) +
  labs(
    title = "Checkpoint differential effect sizes",
    x = "Median shift in high-risk tumors",
    y = NULL,
    color = NULL,
    size = expression(-log[10](italic(P)))
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 16),
    axis.text.y = element_text(face = "bold"),
    legend.position = "top",
    panel.grid.minor = element_blank()
  )

cor_plot_df <- cor_df[cor_df$checkpoint_gene %in% selected_checkpoints$gene_symbol, ]
cor_plot_df <- cor_plot_df[order(cor_plot_df$rho), ]
cor_plot_df$checkpoint_gene <- factor(cor_plot_df$checkpoint_gene, levels = selected_checkpoints$gene_symbol)

p_cor <- ggplot(cor_plot_df, aes(x = rho, y = reorder(checkpoint_gene, rho), fill = rho)) +
  geom_vline(xintercept = 0, color = "#8f8f8f", linewidth = 0.45, linetype = "dashed") +
  geom_col(width = 0.72, color = "white", linewidth = 0.35) +
  geom_text(aes(label = label), hjust = ifelse(cor_plot_df$rho >= 0, -0.08, 1.08), size = 3.4, fontface = "bold") +
  scale_fill_gradient2(low = "#2b6f9e", mid = "#f7f4ef", high = "#c45a49", limits = c(-0.8, 0.8), oob = squish) +
  coord_cartesian(xlim = c(min(-0.15, min(cor_plot_df$rho, na.rm = TRUE) - 0.08), max(0.15, max(cor_plot_df$rho, na.rm = TRUE) + 0.08))) +
  labs(
    title = "Differential checkpoints vs risk score",
    x = expression("Spearman " * rho),
    y = NULL,
    fill = expression(rho)
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 16),
    axis.text.y = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

cycle_long$step <- factor(cycle_long$step, levels = rownames(cycle_scores))
cycle_stats$step <- factor(cycle_stats$step, levels = rownames(cycle_scores))
cycle_long$step_display <- factor(unname(cycle_display[as.character(cycle_long$step)]), levels = unname(cycle_display[rownames(cycle_scores)]))
cycle_stats$step_display <- factor(cycle_stats$step_display, levels = unname(cycle_display[rownames(cycle_scores)]))
cycle_stats$y_pos <- vapply(rownames(cycle_scores), function(step) {
  max(cycle_long$score[cycle_long$step == step], na.rm = TRUE) * 1.06
}, numeric(1))
cycle_stats$delta_label_x <- pmax(cycle_stats$median_low, cycle_stats$median_high) + 0.018

p_cycle_box <- ggplot(cycle_long, aes(x = step_display, y = score, fill = risk_group)) +
  geom_violin(position = position_dodge(width = 0.86), width = 0.88, alpha = 0.18, color = NA, trim = TRUE) +
  geom_boxplot(position = position_dodge(width = 0.86), width = 0.28, outlier.shape = NA, linewidth = 0.45, alpha = 0.98) +
  geom_text(
    data = cycle_stats,
    aes(x = step_display, y = y_pos, label = star),
    inherit.aes = FALSE,
    size = 4.2,
    fontface = "bold"
  ) +
  scale_fill_manual(values = risk_palette) +
  labs(
    title = "TIP seven-step cancer-immunity-cycle activity",
    subtitle = "ssGSEA scores from TIP signature annotation; negative-direction genes subtracted",
    x = NULL,
    y = "ssGSEA score"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 16),
    plot.subtitle = element_text(size = 11, color = "#555555"),
    axis.text.x = element_text(angle = 22, hjust = 1, vjust = 1, face = "bold", size = 10),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "top",
    legend.title = element_blank(),
    plot.margin = margin(8, 8, 20, 10)
  )

p_cycle_delta <- ggplot(cycle_stats, aes(y = reorder(step_display, diff), color = direction)) +
  geom_vline(xintercept = 0, color = "#8f8f8f", linewidth = 0.55, linetype = "dashed") +
  geom_segment(aes(x = median_low, xend = median_high, yend = reorder(step_display, diff)), linewidth = 1.2, alpha = 0.85, color = "#b8b0a5") +
  geom_point(aes(x = median_low), size = 3.2, color = "#2f7f95") +
  geom_point(aes(x = median_high), size = 3.6) +
  geom_text(aes(x = delta_label_x, label = star), hjust = 0, size = 4, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = effect_palette) +
  coord_cartesian(xlim = c(min(cycle_stats$median_low, cycle_stats$median_high) - 0.03, max(cycle_stats$delta_label_x) + 0.03)) +
  labs(
    title = "High-Low cycle score shifts",
    x = "Median ssGSEA score",
    y = NULL,
    color = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 16),
    axis.text.y = element_text(face = "bold"),
    legend.position = "top",
    panel.grid.minor = element_blank()
  )

master <- (p_box / ((p_effect | p_cor) / (p_cycle_box | p_cycle_delta))) +
  plot_annotation(
    title = "Block 22. Immunotherapy-oriented characterization of the mechanobiology risk model",
    theme = theme(
      plot.title = element_text(face = "bold", size = 22, hjust = 0.02, margin = margin(b = 10))
    )
  )

ggsave(file.path(fig_dir, "Block22A_checkpoint_boxplots.png"), p_box, width = 15.5, height = 11.2, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block22A_checkpoint_boxplots.pdf"), p_box, width = 15.5, height = 11.2, bg = "white")
ggsave(file.path(fig_dir, "Block22_panel_A_checkpoint_boxplots.png"), p_box, width = 15.5, height = 11.2, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block22_panel_A_checkpoint_boxplots.pdf"), p_box, width = 15.5, height = 11.2, bg = "white")
ggsave(file.path(fig_dir, "Block22B_checkpoint_effect_summary.png"), p_effect, width = 7.5, height = 8.4, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block22B_checkpoint_effect_summary.pdf"), p_effect, width = 7.5, height = 8.4, bg = "white")
ggsave(file.path(fig_dir, "Block22_panel_B_checkpoint_effect_summary.png"), p_effect, width = 7.5, height = 8.4, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block22_panel_B_checkpoint_effect_summary.pdf"), p_effect, width = 7.5, height = 8.4, bg = "white")
ggsave(file.path(fig_dir, "Block22C_checkpoint_risk_score_spearman.png"), p_cor, width = 9.2, height = 8.4, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block22C_checkpoint_risk_score_spearman.pdf"), p_cor, width = 9.2, height = 8.4, bg = "white")
ggsave(file.path(fig_dir, "Block22_panel_C_checkpoint_risk_score_spearman.png"), p_cor, width = 9.2, height = 8.4, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block22_panel_C_checkpoint_risk_score_spearman.pdf"), p_cor, width = 9.2, height = 8.4, bg = "white")
ggsave(file.path(fig_dir, "Block22D_cycle_boxplots.png"), p_cycle_box, width = 12.5, height = 5.6, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block22D_cycle_boxplots.pdf"), p_cycle_box, width = 12.5, height = 5.6, bg = "white")
ggsave(file.path(fig_dir, "Block22_panel_D_tip_cycle_boxplots.png"), p_cycle_box, width = 12.5, height = 5.6, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block22_panel_D_tip_cycle_boxplots.pdf"), p_cycle_box, width = 12.5, height = 5.6, bg = "white")
ggsave(file.path(fig_dir, "Block22E_cycle_delta_summary.png"), p_cycle_delta, width = 8.0, height = 5.6, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block22E_cycle_delta_summary.pdf"), p_cycle_delta, width = 8.0, height = 5.6, bg = "white")
ggsave(file.path(fig_dir, "Block22_panel_E_tip_cycle_delta_summary.png"), p_cycle_delta, width = 8.0, height = 5.6, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block22_panel_E_tip_cycle_delta_summary.pdf"), p_cycle_delta, width = 8.0, height = 5.6, bg = "white")
ggsave(file.path(fig_dir, "Block22_immunotherapy_analysis_master_figure.png"), master, width = 16.5, height = 21.0, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block22_immunotherapy_analysis_master_figure.pdf"), master, width = 16.5, height = 21.0, bg = "white")
file.copy(file.path(fig_dir, "Block22_immunotherapy_analysis_master_figure.png"), file.path(fig_dir, "Block22_master_clean.png"), overwrite = TRUE)
file.copy(file.path(fig_dir, "Block22_immunotherapy_analysis_master_figure.pdf"), file.path(fig_dir, "Block22_master_clean.pdf"), overwrite = TRUE)

top_high_checkpoint <- selected_checkpoints$gene_symbol[which.max(selected_checkpoints$diff)]
top_cycle_high <- cycle_stats$step[which.max(cycle_stats$diff)]
weakest_checkpoint_signal <- checkpoint_stats$gene_symbol[which.min(abs(checkpoint_stats$diff))]
weakest_cycle_shift <- cycle_stats$step[which.min(abs(cycle_stats$diff))]
low_enriched_checkpoint_flag <- any(checkpoint_stats$diff < 0 & checkpoint_stats$p_value < 0.05)
low_enriched_cycle_flag <- any(cycle_stats$diff < 0 & cycle_stats$p_value < 0.05)

writeLines(
  c(
    paste("n_samples", nrow(risk_df), sep = "\t"),
    paste("checkpoint_panel_size", length(checkpoint_genes), sep = "\t"),
    paste("significant_checkpoint_genes_p_lt_0.05", paste(differential_checkpoints, collapse = ","), sep = "\t"),
    paste("checkpoint_genes_shown_in_figure", paste(selected_checkpoints$gene_symbol, collapse = ","), sep = "\t"),
    paste("top_high_checkpoint", top_high_checkpoint, sep = "\t"),
    paste("weakest_checkpoint_signal", weakest_checkpoint_signal, sep = "\t"),
    paste("low_enriched_checkpoint_detected", low_enriched_checkpoint_flag, sep = "\t"),
    paste("top_cycle_high", top_cycle_high, sep = "\t"),
    paste("weakest_cycle_shift", weakest_cycle_shift, sep = "\t"),
    paste("low_enriched_cycle_step_detected", low_enriched_cycle_flag, sep = "\t"),
    paste("tip_signature_annotation", tip_signature_file, sep = "\t"),
    "tip_method\tTIP official signature annotation; per-step ssGSEA scores calculated from TCGA-LIHC expression, with negative-direction signatures subtracted",
    "master_figure\tfigures/Block22_immunotherapy_analysis_master_figure.png",
    "individual_panels\tBlock22_panel_A_checkpoint_boxplots.png; Block22_panel_B_checkpoint_effect_summary.png; Block22_panel_C_checkpoint_risk_score_spearman.png; Block22_panel_D_tip_cycle_boxplots.png; Block22_panel_E_tip_cycle_delta_summary.png"
  ),
  con = file.path(out_dir, "summary.txt")
)

readme_lines <- c(
  "# Block 22: immunotherapy analysis",
  "",
  "Method implemented:",
  "- Immune checkpoint expression was compared between Block 15 high-risk and low-risk TCGA-LIHC tumors.",
  "- Differential immune checkpoints were correlated with the continuous Block 15 risk score using Spearman correlation.",
  "- TIP seven-step cancer-immunity-cycle activity was scored from the official TIP signature annotation using ssGSEA, subtracting negative-direction signatures from positive-direction signatures.",
  "",
  paste0("Samples: ", nrow(risk_df), " TCGA-LIHC tumors"),
  paste0("Checkpoint panel size: ", length(checkpoint_genes)),
  paste0("Differential checkpoints by P < 0.05: ", length(differential_checkpoints)),
  paste0("Top high-risk checkpoint: ", top_high_checkpoint),
  paste0("Significant TIP steps by P < 0.05: ", paste(cycle_stats$step_display[cycle_stats$p_value < 0.05], collapse = ", ")),
  "",
  "Main outputs:",
  "- `figures/Block22_immunotherapy_analysis_master_figure.png`",
  "- `figures/Block22_panel_A_checkpoint_boxplots.png`",
  "- `figures/Block22_panel_B_checkpoint_effect_summary.png`",
  "- `figures/Block22_panel_C_checkpoint_risk_score_spearman.png`",
  "- `figures/Block22_panel_D_tip_cycle_boxplots.png`",
  "- `figures/Block22_panel_E_tip_cycle_delta_summary.png`",
  "- `data/block22_checkpoint_differential_stats.tsv`",
  "- `data/block22_differential_checkpoint_risk_score_spearman.tsv`",
  "- `data/block22_tip_7step_cancer_immunity_cycle_stats.tsv`"
)
writeLines(readme_lines, con = file.path(out_dir, "README.md"))

file.copy(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), mustWork = TRUE),
          file.path(code_dir, "run_block22_immunotherapy_analysis.R"),
          overwrite = TRUE)
