options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(ggrepel)
  library(oncoPredict)
})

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

message("Project root: ", project_root)

# ============================================================
# Paths
# ============================================================

zip_path <- file.path(
  project_root,
  "data", "drug_sensitivity", "osf", "DataFiles.zip"
)

extract_dir <- file.path(
  project_root,
  "data", "drug_sensitivity", "osf", "DataFiles"
)

expr_path <- file.path(
  project_root,
  "data", "tcga_lihc", "processed", "expr_tpm.tsv"
)

risk_path <- file.path(
  project_root,
  "results", "block15_101_machine_learning", "data",
  "block15_tcga_risk_scores.tsv"
)

output_dir <- file.path(
  project_root,
  "results", "block24_drug_sensitivity_analysis"
)

data_dir <- file.path(output_dir, "data")
fig_dir <- file.path(output_dir, "figures")
code_dir <- file.path(output_dir, "code")

dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(code_dir, recursive = TRUE, showWarnings = FALSE)
unlink(list.files(fig_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE, force = TRUE)

prediction_path <- file.path(data_dir, "block24_drug_predictions_by_sample.tsv")
comparison_path <- file.path(data_dir, "block24_drug_group_comparison.tsv")
differential_path <- file.path(data_dir, "block24_differential_drugs_p_lt_0.05.tsv")
summary_path <- file.path(output_dir, "summary.txt")

if (!file.exists(expr_path)) {
  stop("Expression file not found: ", expr_path)
}

if (!file.exists(risk_path)) {
  stop("Block15 risk score file not found: ", risk_path)
}

if (!file.exists(zip_path)) {
  stop("Missing official oncoPredict data package: ", zip_path)
}

message("Expression file: ", expr_path)
message("Risk file: ", risk_path)
message("Output dir: ", output_dir)

# ============================================================
# Style
# ============================================================

risk_colors <- c(
  "Low" = "#2F6DAE",
  "High" = "#C23B52"
)

risk_soft_colors <- c(
  "Low" = "#9EC3E6",
  "High" = "#E58A9A"
)

direction_colors <- c(
  "High-risk sensitive" = "#C23B52",
  "Low-risk sensitive" = "#2F6DAE"
)

theme_block24 <- function(base_size = 12) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5,
        size = base_size + 2,
        margin = margin(b = 8)
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        size = base_size - 1,
        color = "#555555",
        margin = margin(b = 8)
      ),
      axis.title = element_text(face = "bold", color = "#111111"),
      axis.text = element_text(color = "#111111"),
      legend.title = element_text(face = "bold"),
      legend.position = "top",
      legend.justification = "center",
      panel.grid.major.x = element_line(color = "#E6E6E6", linewidth = 0.45),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      plot.margin = margin(10, 16, 10, 16)
    )
}

theme_box <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = base_size + 2),
      plot.subtitle = element_text(hjust = 0.5, size = base_size - 1, color = "#555555"),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "#111111"),
      strip.background = element_rect(fill = "#F4F4F4", color = "#BDBDBD", linewidth = 0.35),
      strip.text = element_text(face = "bold", size = 9.5),
      panel.grid.minor = element_blank(),
      legend.position = "top",
      legend.title = element_text(face = "bold")
    )
}

# ============================================================
# Helper functions
# ============================================================

safe_wilcox <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]

  if (length(x) < 2 || length(y) < 2) {
    return(NA_real_)
  }

  suppressWarnings(
    wilcox.test(x, y)$p.value
  )
}

p_to_star <- function(p) {
  if (!is.finite(p)) return("NA")
  if (p < 0.001) return("***")
  if (p < 0.01) return("**")
  if (p < 0.05) return("*")
  return("ns")
}

format_p <- function(p) {
  if (!is.finite(p)) return("NA")
  if (p < 1e-4) return(formatC(p, format = "e", digits = 2))
  return(sprintf("%.4f", p))
}

locate_required_files <- function(base_dir) {
  files <- list.files(base_dir, recursive = TRUE, full.names = TRUE)

  expr_candidates <- files[
    grepl("GDSC2_Expr.*\\.rds$", basename(files), ignore.case = TRUE)
  ]

  expr_candidates <- expr_candidates[
    !grepl("short", basename(expr_candidates), ignore.case = TRUE)
  ]

  res_candidates <- files[
    grepl("GDSC2_Res.*\\.rds$", basename(files), ignore.case = TRUE)
  ]

  list(
    training_expr = if (length(expr_candidates) > 0) expr_candidates[[1]] else NA_character_,
    training_res = if (length(res_candidates) > 0) res_candidates[[1]] else NA_character_
  )
}

ensure_training_files <- function(zip_file, target_dir) {
  dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)

  found <- locate_required_files(target_dir)

  if (
    !is.na(found$training_expr) &&
      !is.na(found$training_res) &&
      file.exists(found$training_expr) &&
      file.exists(found$training_res)
  ) {
    return(found)
  }

  zip_listing <- utils::unzip(zip_file, list = TRUE)

  wanted <- zip_listing$Name[
    grepl("GDSC2_Expr.*\\.rds$", basename(zip_listing$Name), ignore.case = TRUE) |
      grepl("GDSC2_Res.*\\.rds$", basename(zip_listing$Name), ignore.case = TRUE)
  ]

  wanted <- wanted[
    !grepl("short", basename(wanted), ignore.case = TRUE)
  ]

  if (length(wanted) < 2) {
    stop("Could not locate GDSC2 training files inside DataFiles.zip")
  }

  utils::unzip(zip_file, files = wanted, exdir = target_dir)

  found <- locate_required_files(target_dir)

  if (!file.exists(found$training_expr) || !file.exists(found$training_res)) {
    stop("Failed to extract GDSC2 training data from DataFiles.zip")
  }

  found
}

load_tcga_test_matrix <- function(expr_file, risk_file) {
  expr <- read.delim(expr_file, check.names = FALSE)
  risk <- read.delim(risk_file, check.names = FALSE)

  required_cols <- c("sample_id", "risk_score")
  missing_cols <- setdiff(required_cols, colnames(risk))

  if (length(missing_cols) > 0) {
    stop("Risk file missing columns: ", paste(missing_cols, collapse = ", "))
  }

  if ("sample_type" %in% colnames(risk)) {
    risk <- subset(risk, sample_type == "Primary Tumor" & is.finite(risk_score))
  } else {
    risk <- subset(risk, is.finite(risk_score))
  }

  if ("risk_group" %in% colnames(risk)) {
    risk$risk_group <- as.character(risk$risk_group)
  } else {
    cutoff <- median(risk$risk_score, na.rm = TRUE)
    risk$risk_group <- ifelse(risk$risk_score >= cutoff, "High", "Low")
  }
  risk$risk_group <- factor(risk$risk_group, levels = c("Low", "High"))

  expr_unique <- expr[!duplicated(expr$gene_name) & expr$gene_name != "", ]
  rownames(expr_unique) <- expr_unique$gene_name

  sample_cols <- intersect(risk$sample_id, colnames(expr_unique))

  if (length(sample_cols) < 20) {
    stop("Too few matched samples between expression matrix and risk table: ", length(sample_cols))
  }

  risk <- risk[match(sample_cols, risk$sample_id), ]

  test_expr <- log2(as.matrix(expr_unique[, sample_cols, drop = FALSE]) + 1)
  rownames(test_expr) <- expr_unique$gene_name
  storage.mode(test_expr) <- "numeric"

  list(
    expr = test_expr,
    risk = risk
  )
}

# ============================================================
# Plot functions
# ============================================================

make_main_box_plot <- function(long_df, comp_df, n_drugs = 8) {
  selected <- comp_df %>%
    filter(is.finite(p_value)) %>%
    arrange(p_value, desc(abs(delta_median))) %>%
    slice_head(n = n_drugs) %>%
    pull(drug)

  if (length(selected) == 0) {
    stop("No drugs available for main boxplot.")
  }

  plot_df <- long_df %>%
    filter(drug %in% selected) %>%
    mutate(
      drug = factor(drug, levels = selected),
      risk_group = factor(risk_group, levels = c("Low", "High"))
    )

  stat_df <- comp_df %>%
    filter(drug %in% selected) %>%
    mutate(
      drug = factor(drug, levels = selected),
      star = vapply(p_value, p_to_star, character(1)),
      label = star
    )

  ypos_df <- plot_df %>%
    group_by(drug) %>%
    summarise(
      y = max(predicted_ic50, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    left_join(stat_df[, c("drug", "label")], by = "drug") %>%
    mutate(y = y + 0.08 * abs(y))

  ggplot(plot_df, aes(drug, predicted_ic50)) +
    geom_violin(
      aes(fill = risk_group),
      position = position_dodge(width = 0.78),
      width = 0.72,
      alpha = 0.36,
      trim = FALSE,
      color = NA
    ) +
    geom_boxplot(
      aes(fill = risk_group),
      position = position_dodge(width = 0.78),
      width = 0.16,
      outlier.shape = NA,
      alpha = 0.90,
      linewidth = 0.35,
      color = "#222222"
    ) +
    geom_point(
      aes(color = risk_group),
      position = position_jitterdodge(
        jitter.width = 0.10,
        dodge.width = 0.78
      ),
      size = 0.62,
      alpha = 0.32,
      show.legend = FALSE
    ) +
    geom_text(
      data = ypos_df,
      aes(x = drug, y = y, label = label),
      inherit.aes = FALSE,
      size = 3.0,
      fontface = "bold",
      color = "#111111"
    ) +
    scale_fill_manual(values = risk_soft_colors, name = "Risk group") +
    scale_color_manual(values = risk_colors) +
    theme_block24(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1, face = "bold"),
      panel.grid.major.y = element_line(color = "#E6E6E6", linewidth = 0.45),
      panel.grid.major.x = element_blank()
    ) +
    labs(
      title = "Top differential GDSC-predicted IC50 values",
      subtitle = "Lower predicted IC50 indicates higher predicted sensitivity",
      x = NULL,
      y = "Predicted IC50"
    ) +
    coord_cartesian(clip = "off")
}

make_rank_plot <- function(comp_df) {
  plot_df_high <- comp_df %>%
    filter(
      sensitivity_group == "High-risk sensitive",
      is.finite(delta_median),
      is.finite(p_value)
    ) %>%
    arrange(p_value, desc(abs(delta_median))) %>%
    slice_head(n = 10)

  plot_df_low <- comp_df %>%
    filter(
      sensitivity_group == "Low-risk sensitive",
      is.finite(delta_median),
      is.finite(p_value)
    ) %>%
    arrange(p_value, desc(abs(delta_median))) %>%
    slice_head(n = 10)

  plot_df <- bind_rows(plot_df_high, plot_df_low) %>%
    distinct(drug, .keep_all = TRUE) %>%
    arrange(delta_median) %>%
    mutate(
      drug = factor(drug, levels = drug),
      logp = -log10(pmax(p_value, 1e-300))
    )

  if (nrow(plot_df) == 0) {
    return(
      ggplot() +
        theme_void() +
        labs(title = "No differential drug candidates available")
    )
  }

  ggplot(plot_df, aes(x = delta_median, y = drug)) +
    geom_segment(
      aes(x = 0, xend = delta_median, yend = drug, color = sensitivity_group),
      linewidth = 1.1,
      alpha = 0.85
    ) +
    geom_point(
      aes(size = logp, fill = sensitivity_group),
      shape = 21,
      color = "white",
      stroke = 0.7,
      alpha = 0.96
    ) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "#777777",
      linewidth = 0.65
    ) +
    scale_color_manual(values = direction_colors) +
    scale_fill_manual(values = direction_colors) +
    scale_size_continuous(range = c(2.4, 7.0)) +
    theme_block24(base_size = 12) +
    theme(
      axis.text.y = element_text(size = 9.5, color = "#222222", face = "bold"),
      legend.position = "bottom",
      panel.grid.major.y = element_blank(),
      panel.grid.major.x = element_line(color = "#E6E6E6", linewidth = 0.45)
    ) +
    labs(
      title = "Ranked differential GDSC-predicted IC50 values",
      subtitle = "Delta median IC50 = High-risk minus Low-risk",
      x = "Delta median predicted IC50",
      y = NULL,
      color = NULL,
      fill = NULL,
      size = expression(-log[10](italic(P)))
    )
}

make_box_plot <- function(long_df, comp_df, target_direction, title_text) {
  selected <- comp_df %>%
    filter(sensitivity_group == target_direction, is.finite(p_value)) %>%
    arrange(p_value, desc(abs(delta_median))) %>%
    slice_head(n = 6) %>%
    pull(drug)

  if (length(selected) == 0) {
    selected <- comp_df %>%
      filter(is.finite(p_value)) %>%
      arrange(p_value, desc(abs(delta_median))) %>%
      slice_head(n = 6) %>%
      pull(drug)
  }

  plot_df <- long_df %>%
    filter(drug %in% selected) %>%
    mutate(
      drug = factor(drug, levels = selected),
      risk_group = factor(risk_group, levels = c("Low", "High"))
    )

  stat_df <- comp_df %>%
    filter(drug %in% selected) %>%
    mutate(
      drug = factor(drug, levels = selected),
      label = vapply(p_value, p_to_star, character(1))
    )
  ypos_df <- plot_df %>%
    group_by(drug) %>%
    summarise(
      y = max(predicted_ic50, na.rm = TRUE),
      y_range = diff(range(predicted_ic50, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    mutate(
      y_range = ifelse(is.finite(y_range) & y_range > 0, y_range, abs(y)),
      y = y + 0.10 * ifelse(is.finite(y_range) & y_range > 0, y_range, 1)
    ) %>%
    left_join(stat_df[, c("drug", "label")], by = "drug")

  ggplot(plot_df, aes(risk_group, predicted_ic50, fill = risk_group)) +
    geom_violin(
      width = 0.82,
      alpha = 0.32,
      color = NA,
      trim = FALSE
    ) +
    geom_boxplot(
      width = 0.28,
      outlier.shape = NA,
      alpha = 0.95,
      linewidth = 0.45,
      color = "#222222"
    ) +
    geom_point(
      aes(color = risk_group),
      position = position_jitter(width = 0.12, height = 0),
      size = 0.55,
      alpha = 0.28,
      show.legend = FALSE
    ) +
    stat_summary(
      fun = median,
      geom = "point",
      shape = 23,
      size = 2.4,
      fill = "white",
      color = "#111111",
      stroke = 0.7
    ) +
    geom_text(
      data = ypos_df,
      aes(x = 1.5, y = y, label = label),
      inherit.aes = FALSE,
      size = 3.4,
      fontface = "bold",
      color = "#111111"
    ) +
    facet_wrap(~drug, scales = "free_y", ncol = 3) +
    scale_fill_manual(values = risk_soft_colors) +
    scale_color_manual(values = risk_colors) +
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
      plot.subtitle = element_text(hjust = 0.5, size = 10, color = "#555555"),
      strip.background = element_rect(fill = "#F4F4F4", color = "#BDBDBD", linewidth = 0.35),
      strip.text = element_text(face = "bold", size = 9.5),
      legend.position = "none",
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(color = "#E6E6E6", linewidth = 0.4),
      axis.text.x = element_text(size = 9, face = "bold"),
      axis.title = element_text(face = "bold")
    ) +
    labs(
      title = title_text,
      subtitle = "Lower predicted IC50 indicates higher predicted sensitivity",
      x = NULL,
      y = "Predicted IC50"
    )
}

# ============================================================
# Load data and run prediction
# ============================================================

training_files <- ensure_training_files(zip_path, extract_dir)
tcga <- load_tcga_test_matrix(expr_path, risk_path)

message("Matched TCGA samples: ", nrow(tcga$risk))

if (file.exists(prediction_path)) {
  message("Loading existing prediction matrix: ", prediction_path)

  pred_df <- read.delim(prediction_path, check.names = FALSE)
  rownames(pred_df) <- pred_df$sample_id
  pred_df$sample_id <- NULL
  pred_mat <- as.matrix(pred_df)

} else {
  message("Running oncoPredict drug response prediction...")

  training_expr <- readRDS(training_files$training_expr)
  training_res <- readRDS(training_files$training_res)

  training_res <- exp(as.matrix(training_res))

  storage.mode(training_expr) <- "numeric"
  storage.mode(training_res) <- "numeric"

  pred_mat <- oncoPredict::calcPhenotype(
    trainingExprData = training_expr,
    trainingPtype = training_res,
    testExprData = tcga$expr,
    batchCorrect = "standardize",
    powerTransformPhenotype = TRUE,
    removeLowVaryingGenes = 0.2,
    minNumSamples = 10,
    selection = 1,
    printOutput = TRUE,
    pcr = FALSE,
    removeLowVaringGenesFrom = "rawData",
    report_pc = FALSE,
    cc = FALSE,
    percent = 80,
    rsq = FALSE,
    folder = FALSE
  )

  pred_out <- data.frame(
    sample_id = rownames(pred_mat),
    pred_mat,
    check.names = FALSE
  )

  write.table(
    pred_out,
    prediction_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

common_samples <- intersect(tcga$risk$sample_id, rownames(pred_mat))

if (length(common_samples) < 20) {
  stop("Too few samples shared by risk table and predicted IC50 matrix.")
}

tcga$risk <- tcga$risk[match(common_samples, tcga$risk$sample_id), ]
pred_mat <- pred_mat[common_samples, , drop = FALSE]

# ============================================================
# Long table and group comparison
# ============================================================

pred_long <- data.frame(
  sample_id = rownames(pred_mat),
  pred_mat,
  check.names = FALSE
) %>%
  tidyr::pivot_longer(
    cols = -sample_id,
    names_to = "drug",
    values_to = "predicted_ic50"
  ) %>%
  left_join(
    tcga$risk[, c("sample_id", "risk_group", "risk_score")],
    by = "sample_id"
  )

comp_list <- lapply(
  colnames(pred_mat),
  function(drug_name) {
    vals_high <- pred_mat[tcga$risk$risk_group == "High", drug_name]
    vals_low <- pred_mat[tcga$risk$risk_group == "Low", drug_name]

    median_high <- median(vals_high, na.rm = TRUE)
    median_low <- median(vals_low, na.rm = TRUE)
    delta_median <- median_high - median_low

    data.frame(
      drug = drug_name,
      n_high = sum(is.finite(vals_high)),
      n_low = sum(is.finite(vals_low)),
      median_high = median_high,
      median_low = median_low,
      delta_median = delta_median,
      p_value = safe_wilcox(vals_high, vals_low),
      stringsAsFactors = FALSE
    )
  }
)

comp_df <- bind_rows(comp_list) %>%
  mutate(
    FDR = p.adjust(p_value, method = "BH"),
    significant_p_lt_0.05 = p_value < 0.05,
    sensitivity_group = ifelse(
      delta_median < 0,
      "High-risk sensitive",
      "Low-risk sensitive"
    )
  ) %>%
  arrange(p_value, desc(abs(delta_median)))

write.table(
  comp_df,
  comparison_path,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  comp_df %>% filter(significant_p_lt_0.05),
  differential_path,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ============================================================
# Figures
# ============================================================

p_main_box <- make_main_box_plot(pred_long, comp_df, n_drugs = 8)
p_rank <- make_rank_plot(comp_df)

# Short titles to avoid overlap
p_high <- make_box_plot(
  pred_long,
  comp_df,
  "High-risk sensitive",
  "High-risk sensitive candidate drugs"
)

p_low <- make_box_plot(
  pred_long,
  comp_df,
  "Low-risk sensitive",
  "Low-risk sensitive candidate drugs"
)

# Move D/E panels visually to the left in the combined figure
# margin order: top, right, bottom, left
p_high <- p_high + theme(
  plot.margin = margin(8, 45, 8, 0),
  axis.title.y = element_text(margin = margin(r = 2))
)

p_low <- p_low + theme(
  plot.margin = margin(8, 45, 8, 0),
  axis.title.y = element_text(margin = margin(r = 2))
)

# ============================================================
# Save single panels
# ============================================================

ggsave(
  file.path(fig_dir, "Block24A_top_differential_drug_violin.png"),
  p_main_box,
  width = 10.2,
  height = 5.8,
  dpi = 320,
  bg = "white"
)

ggsave(
  file.path(fig_dir, "Block24B_ranked_differential_drug_lollipop.png"),
  p_rank,
  width = 8.8,
  height = 6.8,
  dpi = 320,
  bg = "white"
)

ggsave(
  file.path(fig_dir, "Block24C_high_risk_sensitive_boxplot.png"),
  p_high,
  width = 9.8,
  height = 6.8,
  dpi = 320,
  bg = "white"
)

ggsave(
  file.path(fig_dir, "Block24D_low_risk_sensitive_boxplot.png"),
  p_low,
  width = 9.8,
  height = 6.8,
  dpi = 320,
  bg = "white"
)

ggsave(
  file.path(fig_dir, "Block24A_top_differential_drug_violin.pdf"),
  p_main_box,
  width = 10.2,
  height = 5.8,
  bg = "white"
)

ggsave(
  file.path(fig_dir, "Block24B_ranked_differential_drug_lollipop.pdf"),
  p_rank,
  width = 8.8,
  height = 6.8,
  bg = "white"
)

ggsave(
  file.path(fig_dir, "Block24C_high_risk_sensitive_boxplot.pdf"),
  p_high,
  width = 9.8,
  height = 6.8,
  bg = "white"
)

ggsave(
  file.path(fig_dir, "Block24D_low_risk_sensitive_boxplot.pdf"),
  p_low,
  width = 9.8,
  height = 6.8,
  bg = "white"
)

# ============================================================
# Master figure: A-D
# ============================================================

panel_master <- (
  p_main_box /
    p_rank /
    (p_high | p_low)
) +
  plot_layout(
    heights = c(0.95, 1.05, 1.25)
  ) +
  plot_annotation(
    title = "Block 24. GDSC2-predicted IC50 drug sensitivity analysis",
    subtitle = "Predicted IC50 values were compared between Block15 high- and low-risk TCGA-LIHC tumors.",
    tag_levels = "A"
  ) &
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 17),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "#555555"),
    plot.tag = element_text(face = "bold", size = 18)
  )

ggsave(
  file.path(fig_dir, "Block24_drug_sensitivity_master_figure.png"),
  panel_master,
  width = 16.5,
  height = 17.0,
  dpi = 320,
  bg = "white"
)

ggsave(
  file.path(fig_dir, "Block24_drug_sensitivity_master_figure.pdf"),
  panel_master,
  width = 16.5,
  height = 17.0,
  bg = "white"
)

invisible(file.copy(
  file.path(fig_dir, "Block24_drug_sensitivity_master_figure.png"),
  file.path(fig_dir, "Block24_master_clean.png"),
  overwrite = TRUE
))
invisible(file.copy(
  file.path(fig_dir, "Block24_drug_sensitivity_master_figure.pdf"),
  file.path(fig_dir, "Block24_master_clean.pdf"),
  overwrite = TRUE
))

panel_aliases <- data.frame(
  source = c(
    "Block24A_top_differential_drug_violin",
    "Block24B_ranked_differential_drug_lollipop",
    "Block24C_high_risk_sensitive_boxplot",
    "Block24D_low_risk_sensitive_boxplot"
  ),
  alias = c(
    "Block24_panel_A_top_differential_drug_violin",
    "Block24_panel_B_ranked_differential_drug_lollipop",
    "Block24_panel_C_high_risk_sensitive_boxplot",
    "Block24_panel_D_low_risk_sensitive_boxplot"
  ),
  stringsAsFactors = FALSE
)
for (i in seq_len(nrow(panel_aliases))) {
  for (ext in c("png", "pdf")) {
    invisible(file.copy(
      file.path(fig_dir, paste0(panel_aliases$source[i], ".", ext)),
      file.path(fig_dir, paste0(panel_aliases$alias[i], ".", ext)),
      overwrite = TRUE
    ))
  }
}

# ============================================================
# Compact manuscript figure: A-B only
# Recommended for main text
# ============================================================

panel_compact <- (
  p_main_box /
    p_rank
) +
  plot_layout(
    heights = c(0.90, 1.00)
  ) +
  plot_annotation(
    title = "Block 24. GDSC2-predicted IC50 in high- and low-risk groups",
    subtitle = "Lower predicted IC50 indicates higher predicted sensitivity.",
    tag_levels = "A"
  ) &
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 17),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "#555555"),
    plot.tag = element_text(face = "bold", size = 18)
  )

ggsave(
  file.path(fig_dir, "Block24_drug_sensitivity_compact_AB.png"),
  panel_compact,
  width = 12.0,
  height = 11.5,
  dpi = 320,
  bg = "white"
)

ggsave(
  file.path(fig_dir, "Block24_drug_sensitivity_compact_AB.pdf"),
  panel_compact,
  width = 12.0,
  height = 11.5,
  bg = "white"
)

# ============================================================
# Summary
# ============================================================

top_high <- comp_df %>%
  filter(sensitivity_group == "High-risk sensitive") %>%
  arrange(p_value, delta_median) %>%
  slice_head(n = 10) %>%
  pull(drug)

top_low <- comp_df %>%
  filter(sensitivity_group == "Low-risk sensitive") %>%
  arrange(p_value, desc(delta_median)) %>%
  slice_head(n = 10) %>%
  pull(drug)

summary_lines <- c(
  paste("method", "oncoPredict calcPhenotype using GDSC2 training expression and exp-transformed GDSC2 ln(IC50) response data", sep = "\t"),
  paste("training_expression", training_files$training_expr, sep = "\t"),
  paste("training_response", training_files$training_res, sep = "\t"),
  paste("training_response_transform", "exp(GDSC2_Res) because oncoPredict vignette states GDSC2_Res contains log/ln IC50 values", sep = "\t"),
  paste("n_samples", nrow(tcga$risk), sep = "\t"),
  paste("n_low_risk", sum(tcga$risk$risk_group == "Low"), sep = "\t"),
  paste("n_high_risk", sum(tcga$risk$risk_group == "High"), sep = "\t"),
  paste("n_drugs_predicted", ncol(pred_mat), sep = "\t"),
  paste("n_p_lt_0.05", sum(comp_df$p_value < 0.05, na.rm = TRUE), sep = "\t"),
  paste("n_fdr_lt_0.05", sum(comp_df$FDR < 0.05, na.rm = TRUE), sep = "\t"),
  paste("top_high_risk_sensitive", paste(top_high, collapse = ","), sep = "\t"),
  paste("top_low_risk_sensitive", paste(top_low, collapse = ","), sep = "\t"),
  paste("prediction_matrix", prediction_path, sep = "\t"),
  paste("comparison_table", comparison_path, sep = "\t"),
  paste("differential_drugs_p_lt_0.05", differential_path, sep = "\t"),
  paste("master_figure", file.path(fig_dir, "Block24_drug_sensitivity_master_figure.png"), sep = "\t"),
  paste("compact_figure", file.path(fig_dir, "Block24_drug_sensitivity_compact_AB.png"), sep = "\t"),
  paste("individual_panels", paste(paste0(panel_aliases$alias, ".png/.pdf"), collapse = ","), sep = "\t")
)

writeLines(summary_lines, summary_path)

readme_lines <- c(
  "# Block24 drug sensitivity analysis",
  "",
  "This block follows the Block 24 analysis specification: estimate GDSC drug IC50 values in the block15 prognostic training cohort, compare high- versus low-risk groups, and retain differential drugs with P < 0.05.",
  "",
  "## Inputs",
  "",
  paste0("- TCGA-LIHC TPM expression matrix: `", expr_path, "`"),
  paste0("- Block15 risk table: `", risk_path, "`"),
  paste0("- GDSC2 training expression: `", training_files$training_expr, "`"),
  paste0("- GDSC2 response: `", training_files$training_res, "`"),
  "",
  "## Method",
  "",
  "`oncoPredict::calcPhenotype` was used to predict GDSC2 drug IC50 values in TCGA-LIHC samples. Predicted IC50 values were compared between block15 High and Low risk groups using the Wilcoxon rank-sum test. Differential drugs are defined by the analysis-plan threshold P < 0.05. Lower predicted IC50 indicates higher predicted sensitivity.",
  "",
  "## Results",
  "",
  paste0("- Matched TCGA-LIHC samples: ", nrow(tcga$risk)),
  paste0("- Low-risk samples: ", sum(tcga$risk$risk_group == "Low")),
  paste0("- High-risk samples: ", sum(tcga$risk$risk_group == "High")),
  paste0("- Predicted GDSC2 drugs: ", ncol(pred_mat)),
  paste0("- Differential drugs with P < 0.05: ", sum(comp_df$p_value < 0.05, na.rm = TRUE)),
  paste0("- Differential drugs with FDR < 0.05: ", sum(comp_df$FDR < 0.05, na.rm = TRUE)),
  paste0("- Top high-risk sensitive drugs: ", paste(top_high, collapse = ", ")),
  paste0("- Top low-risk sensitive drugs: ", paste(top_low, collapse = ", ")),
  "",
  "## Outputs",
  "",
  "- `data/block24_drug_predictions_by_sample.tsv`",
  "- `data/block24_drug_group_comparison.tsv`",
  "- `data/block24_differential_drugs_p_lt_0.05.tsv`",
  "- `figures/Block24_drug_sensitivity_master_figure.png` and `.pdf`",
  "- `figures/Block24_master_clean.png` and `.pdf`",
  "- `figures/Block24_panel_A_top_differential_drug_violin.png` and `.pdf`",
  "- `figures/Block24_panel_B_ranked_differential_drug_lollipop.png` and `.pdf`",
  "- `figures/Block24_panel_C_high_risk_sensitive_boxplot.png` and `.pdf`",
  "- `figures/Block24_panel_D_low_risk_sensitive_boxplot.png` and `.pdf`",
  "- `code/run_block24_drug_sensitivity.R`"
)
writeLines(readme_lines, file.path(output_dir, "README.md"))

# ============================================================
# Backup script
# ============================================================

script_path <- if (length(script_file) == 1) normalizePath(sub("^--file=", "", script_file), mustWork = FALSE) else file.path(project_root, "scripts", "run_block24_drug_sensitivity.R")
if (file.exists(script_path)) {
  script_target <- normalizePath(file.path(code_dir, basename(script_path)), mustWork = FALSE)
  if (!identical(normalizePath(script_path, mustWork = TRUE), script_target)) {
    invisible(file.copy(script_path, script_target, overwrite = TRUE))
  }
}

message("Done. Output saved in: ", fig_dir)
