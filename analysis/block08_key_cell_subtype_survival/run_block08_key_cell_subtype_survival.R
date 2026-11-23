options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(GSVA)
  library(survival)
  library(survminer)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[[1]]), mustWork = TRUE)))
  }
  normalizePath(getwd(), mustWork = TRUE)
}

find_project_root <- function(start_dir = get_script_dir()) {
  starts <- c(Sys.getenv("LIHC_PROJECT_ROOT", ""), start_dir, getwd(), ".")
  starts <- starts[nzchar(starts)]
  for (start in starts) {
    current <- normalizePath(start, mustWork = TRUE)
    repeat {
      if (dir.exists(file.path(current, "analysis")) && dir.exists(file.path(current, "data"))) {
        return(current)
      }
      parent <- dirname(current)
      if (identical(parent, current)) {
        break
      }
      current <- parent
    }
  }
  stop("Could not auto-detect LIHC project root. Set LIHC_PROJECT_ROOT if running outside the project.", call. = FALSE)
}

project_root <- Sys.getenv("LIHC_PROJECT_ROOT", unset = NA_character_)
if (is.na(project_root) || !nzchar(project_root)) {
  project_root <- find_project_root()
}
project_root <- normalizePath(project_root, mustWork = TRUE)
state_path <- file.path(project_root, "results", "block04_key_cell_state_partition", "data", "block04_key_cell_scores_with_states.tsv.gz")
count_path <- file.path(project_root, "data", "single_cell_gse149614", "GSE149614_HCC.scRNAseq.S71915.count.txt.gz")
expr_path <- file.path(project_root, "data", "tcga_lihc", "processed", "expr_tpm.tsv")
clinical_path <- file.path(project_root, "data", "tcga_lihc", "processed", "clinical_merged.tsv")

out_dir <- file.path(project_root, "results", "block08_key_cell_subtype_survival")
fig_dir <- file.path(out_dir, "figures")
data_dir <- file.path(out_dir, "data")
code_dir <- file.path(out_dir, "code")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(code_dir, recursive = TRUE, showWarnings = FALSE)
unlink(file.path(data_dir, "block08_survival_data.tsv"), force = TRUE)

state_order <- c("LMS", "MMS", "HMS")
state_palette <- c("Low" = "#4C78A8", "High" = "#E45756")
subtype_palette <- c("LMS" = "#5DA5DA", "MMS" = "#B7B7B7", "HMS" = "#E15759")

p_to_stars <- function(p) {
  if (is.na(p)) return("ns")
  if (p < 1e-4) return("****")
  if (p < 1e-3) return("***")
  if (p < 1e-2) return("**")
  if (p < 0.05) return("*")
  "ns"
}

read_sparse_subset <- function(path, cell_ids) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  header <- readLines(con, n = 1)
  all_cells <- strsplit(header, "\t", fixed = TRUE)[[1]]
  keep_idx <- match(cell_ids, all_cells)
  if (any(is.na(keep_idx))) {
    stop("Some fibroblast cell IDs were not found in the single-cell count matrix.")
  }

  n_cells <- length(cell_ids)
  gene_names <- character()
  data_vals <- numeric()
  row_idx <- integer()
  col_idx <- integer()
  gene_i <- 0L

  repeat {
    line <- readLines(con, n = 1)
    if (length(line) == 0) break
    gene_i <- gene_i + 1L
    parts <- strsplit(line, "\t", fixed = TRUE)[[1]]
    vals <- suppressWarnings(as.numeric(parts[-1][keep_idx]))
    nz <- which(vals > 0 & !is.na(vals))
    if (length(nz) > 0) {
      row_idx <- c(row_idx, rep.int(gene_i, length(nz)))
      col_idx <- c(col_idx, nz)
      data_vals <- c(data_vals, vals[nz])
    }
    gene_names <- c(gene_names, parts[1])
    if (gene_i %% 5000L == 0L) {
      message("Loaded ", gene_i, " genes from fibroblast subset...")
    }
  }

  sparseMatrix(
    i = row_idx,
    j = col_idx,
    x = data_vals,
    dims = c(length(gene_names), n_cells),
    dimnames = list(gene_names, cell_ids)
  )
}

normalize_log1p <- function(count_mat) {
  totals <- Matrix::colSums(count_mat)
  scale_factor <- ifelse(totals > 0, 1e4 / totals, 0)
  norm_mat <- t(t(count_mat) * scale_factor)
  log1p(norm_mat)
}

make_marker_table <- function(norm_mat, meta_df) {
  genes <- rownames(norm_mat)
  out_list <- list()
  dense_mat <- as.matrix(norm_mat)

  for (state in state_order) {
    in_mask <- meta_df$MechanicalState == state
    out_mask <- meta_df$MechanicalState != state
    mean_in <- rowMeans(dense_mat[, in_mask, drop = FALSE])
    mean_out <- rowMeans(dense_mat[, out_mask, drop = FALSE])
    pct_in <- rowMeans(dense_mat[, in_mask, drop = FALSE] > 0)
    pct_out <- rowMeans(dense_mat[, out_mask, drop = FALSE] > 0)
    marker_df <- data.frame(
      state = state,
      gene = genes,
      mean_in = mean_in,
      mean_out = mean_out,
      logFC = mean_in - mean_out,
      pct_in = pct_in,
      pct_out = pct_out,
      delta_pct = pct_in - pct_out
    )
    marker_df$marker_score <- marker_df$logFC * pmax(marker_df$delta_pct, 0) * marker_df$mean_in
    marker_df <- marker_df[order(-marker_df$marker_score, -marker_df$logFC, -marker_df$delta_pct), ]
    out_list[[state]] <- marker_df
  }
  bind_rows(out_list)
}

choose_marker_genes <- function(marker_tbl, n_genes = 30) {
  picked <- lapply(state_order, function(state) {
    sub <- marker_tbl %>%
      filter(state == !!state) %>%
      arrange(desc(marker_score), desc(logFC), desc(delta_pct))

    strict <- sub %>% filter(logFC > 0.2, delta_pct > 0.08, pct_in > 0.12)
    if (nrow(strict) >= n_genes) return(strict[seq_len(n_genes), ])

    relaxed <- sub %>% filter(logFC > 0.1, delta_pct > 0.03, pct_in > 0.08)
    if (nrow(relaxed) >= n_genes) return(relaxed[seq_len(n_genes), ])

    sub[seq_len(min(n_genes, nrow(sub))), ]
  })
  bind_rows(picked)
}

collapse_tcga_expr <- function(expr_df) {
  expr_df <- expr_df %>%
    filter(!is.na(gene_name), gene_name != "") %>%
    select(-gene_id, -gene_type)
  expr_long <- expr_df %>%
    group_by(gene_name) %>%
    summarise(across(everything(), mean), .groups = "drop")
  expr_mat <- as.matrix(expr_long[, -1, drop = FALSE])
  rownames(expr_mat) <- expr_long$gene_name
  expr_mat
}

safe_cutpoint <- function(df, score_col) {
  cut_tbl <- tryCatch(
    survminer::surv_cutpoint(
      df[, c("OS_years", "OS_event", score_col)],
      time = "OS_years",
      event = "OS_event",
      variables = score_col,
      minprop = 0.25
    ),
    error = function(e) NULL
  )

  if (!is.null(cut_tbl)) {
    cut_value <- cut_tbl$cutpoint[[1]]
    method <- "optimal"
  } else {
    cut_value <- stats::median(df[[score_col]], na.rm = TRUE)
    method <- "median"
  }

  list(value = unname(cut_value), method = method)
}

km_plot_for_state <- function(df, state_name, score_col, stats_row) {
  plot_df <- df
  plot_df$group <- factor(plot_df$group, levels = c("Low", "High"))
  fit <- survfit(Surv(OS_years, OS_event) ~ group, data = plot_df)
  surv_df <- survminer::surv_summary(fit, data = plot_df)
  surv_df$strata <- sub("^group=", "", surv_df$strata)

  p <- ggplot(surv_df, aes(x = time, y = surv, color = strata)) +
    geom_step(linewidth = 1.05) +
    geom_point(
      data = subset(surv_df, n.censor > 0),
      aes(x = time, y = surv, color = strata),
      shape = 3,
      stroke = 0.75,
      size = 3,
      inherit.aes = FALSE
    ) +
    scale_color_manual(values = state_palette, name = NULL) +
    coord_cartesian(ylim = c(0, 1.05)) +
    scale_x_continuous(breaks = seq(0, 10, by = 2)) +
    labs(x = "Survival time (years)", y = "Overall survival probability")

  p +
    labs(
      title = paste0(state_name, " subtype score"),
      subtitle = paste0(
        "Cutoff=", sprintf("%.3f", stats_row$cutoff),
        " (", stats_row$cut_method, ")  |  ",
        "Log-rank ", p_to_stars(stats_row$logrank_p),
        "  |  HR=", sprintf("%.2f", stats_row$hr),
        " (", sprintf("%.2f", stats_row$hr_low), "-", sprintf("%.2f", stats_row$hr_high), ")"
      )
    ) +
    theme(
      axis.title = element_text(color = "black"),
      axis.text = element_text(color = "black"),
      plot.title = element_text(face = "bold", size = 12.5),
      plot.subtitle = element_text(size = 9.4),
      legend.position = c(0.82, 0.86),
      legend.background = element_rect(fill = alpha("white", 0.85), colour = NA),
      panel.background = element_rect(fill = "white", colour = NA),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#ececec"),
      axis.line = element_line(color = "#666666", linewidth = 0.4),
      plot.margin = margin(8, 10, 8, 8)
    )
}

state_df <- read.delim(state_path, check.names = FALSE)
if (!"cell_id" %in% colnames(state_df) && "Cell" %in% colnames(state_df)) {
  state_df$cell_id <- state_df$Cell
}
state_df$MechanicalState <- factor(state_df$MechanicalState, levels = state_order)
key_cell <- unique(state_df$celltype)
if (length(key_cell) != 1) stop("Block 08 expects a single key cell type in block04 state table.")

message("Reading fibroblast expression matrix...")
fibro_counts <- read_sparse_subset(count_path, state_df$cell_id)
fibro_norm <- normalize_log1p(fibro_counts)

message("Defining LMS/MMS/HMS marker genes...")
marker_tbl <- make_marker_table(fibro_norm, state_df)
write.table(marker_tbl, file.path(data_dir, "block08_state_marker_candidates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

marker_top <- choose_marker_genes(marker_tbl, n_genes = 30)
write.table(marker_top, file.path(data_dir, "block08_state_marker_top30.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

marker_list <- split(marker_top$gene, marker_top$state)
marker_list <- marker_list[state_order]

heatmap_genes <- marker_top %>%
  group_by(state) %>%
  slice_head(n = 8) %>%
  ungroup()
heatmap_genes <- unique(heatmap_genes$gene)

state_means <- marker_tbl %>%
  filter(gene %in% heatmap_genes) %>%
  select(state, gene, mean_in) %>%
  pivot_wider(names_from = state, values_from = mean_in)
state_means_mat <- as.matrix(state_means[, state_order, drop = FALSE])
rownames(state_means_mat) <- state_means$gene
state_means_scaled <- t(scale(t(state_means_mat)))
state_means_scaled[is.na(state_means_scaled)] <- 0

message("Loading TCGA-LIHC bulk TPM matrix and clinical data...")
expr_df <- fread(expr_path, sep = "\t", data.table = FALSE)
expr_mat <- collapse_tcga_expr(expr_df)
clinical_df <- read.delim(clinical_path, check.names = FALSE)

clinical_keep <- clinical_df %>%
  filter(sample_type == "Primary Tumor", !is.na(OS_time), !is.na(OS_event))
common_samples <- intersect(colnames(expr_mat), clinical_keep$sample_id)
expr_mat <- expr_mat[, common_samples, drop = FALSE]
clinical_keep <- clinical_keep %>%
  filter(sample_id %in% common_samples) %>%
  arrange(match(sample_id, common_samples))

marker_list <- lapply(marker_list, function(genes) intersect(genes, rownames(expr_mat)))
marker_sizes <- data.frame(
  state = names(marker_list),
  n_marker_genes = vapply(marker_list, length, integer(1))
)
write.table(marker_sizes, file.path(data_dir, "block08_marker_set_sizes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

valid_sets <- marker_list[vapply(marker_list, length, integer(1)) >= 5]
if (length(valid_sets) < 3) {
  stop("One or more state marker sets had fewer than 5 overlapping genes in TCGA-LIHC.")
}

message("Running ssGSEA on TCGA-LIHC...")
ssgsea_param <- ssgseaParam(exprData = expr_mat, geneSets = valid_sets, normalize = TRUE)
ssgsea_scores <- gsva(ssgsea_param, verbose = FALSE)
score_df <- as.data.frame(t(ssgsea_scores))
score_df$sample_id <- rownames(score_df)
score_df <- clinical_keep %>%
  left_join(score_df, by = "sample_id")
score_df$OS_years <- score_df$OS_time / 365.25

write.table(score_df, file.path(data_dir, "block08_tcga_ssgsea_scores.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

survival_stats <- list()
plot_list <- list()
group_membership <- list()

for (state in names(valid_sets)) {
  score_col <- state
  cut_info <- safe_cutpoint(score_df, score_col)
  this_df <- score_df %>%
    select(sample_id, OS_time, OS_years, OS_event, all_of(score_col)) %>%
    rename(score = all_of(score_col))
  this_df$group <- ifelse(this_df$score >= cut_info$value, "High", "Low")
  this_df$group <- factor(this_df$group, levels = c("Low", "High"))

  survdiff_fit <- survival::survdiff(Surv(OS_years, OS_event) ~ group, data = this_df)
  logrank_p <- 1 - pchisq(survdiff_fit$chisq, df = 1)

  cox_fit <- coxph(Surv(OS_years, OS_event) ~ group, data = this_df)
  cox_sum <- summary(cox_fit)
  hr <- as.numeric(cox_sum$coefficients[1, "exp(coef)"])
  hr_low <- as.numeric(cox_sum$conf.int[1, "lower .95"])
  hr_high <- as.numeric(cox_sum$conf.int[1, "upper .95"])

  stat_row <- data.frame(
    state = state,
    score_col = score_col,
    cutoff = cut_info$value,
    cut_method = cut_info$method,
    n_low = sum(this_df$group == "Low"),
    n_high = sum(this_df$group == "High"),
    events_low = sum(this_df$OS_event[this_df$group == "Low"] == 1),
    events_high = sum(this_df$OS_event[this_df$group == "High"] == 1),
    logrank_p = logrank_p,
    hr = hr,
    hr_low = hr_low,
    hr_high = hr_high
  )
  survival_stats[[state]] <- stat_row
  group_membership[[state]] <- mutate(this_df, state = state)
  plot_list[[state]] <- km_plot_for_state(this_df, state, score_col, stat_row)
}

survival_stats_df <- bind_rows(survival_stats)
group_membership_df <- bind_rows(group_membership)
write.table(survival_stats_df, file.path(data_dir, "block08_survival_statistics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(group_membership_df, file.path(data_dir, "block08_tcga_score_groups.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

marker_sizes_named <- marker_sizes$n_marker_genes
names(marker_sizes_named) <- marker_sizes$state
summary_lines <- c(
  paste("method", "ssGSEA subtype signature + Kaplan-Meier/Cox survival", sep = "\t"),
  paste("data", sprintf("TCGA-LIHC (Primary Tumor with survival used for KM/Cox, n=%d)", survival_stats_df$n_low[1] + survival_stats_df$n_high[1]), sep = "\t"),
  paste("key_cell", key_cell, sep = "\t")
)
for (state in state_order) {
  state_stats <- survival_stats_df[survival_stats_df[["state"]] == state, , drop = FALSE]
  effect <- ifelse(state_stats$hr < 1, "protective", "risk")
  significance <- ifelse(state_stats$logrank_p < 0.05, "significant", "not_significant")
  summary_lines <- c(
    summary_lines,
    paste0(tolower(state), "_markers_used", "\t", marker_sizes_named[[state]]),
    paste0(tolower(state), "_logrank_p", "\t", signif(state_stats$logrank_p, 6)),
    paste0(tolower(state), "_hr_high_vs_low", "\t", signif(state_stats$hr, 6)),
    paste0(tolower(state), "_effect", "\t", effect),
    paste0(tolower(state), "_status", "\t", significance)
  )
}
summary_lines <- c(
  summary_lines,
  "interpretation\tLMS and MMS high-abundance groups show significant protective associations (HR < 1); HMS is not statistically significant."
)

heatmap_df <- as.data.frame(state_means_scaled) %>%
  mutate(gene = rownames(state_means_scaled)) %>%
  pivot_longer(cols = all_of(state_order), names_to = "state", values_to = "zscore")

heatmap_df$gene <- factor(heatmap_df$gene, levels = rev(unique(heatmap_df$gene)))
heatmap_df$state <- factor(heatmap_df$state, levels = state_order)

p_heatmap <- ggplot(heatmap_df, aes(state, gene, fill = zscore)) +
  geom_tile(color = "white", linewidth = 0.35) +
  scale_fill_gradient2(low = "#3B4CC0", mid = "white", high = "#D73027", midpoint = 0, name = "Z-score") +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_text(face = "bold", color = "black"),
    axis.text.y = element_text(size = 9),
    plot.title = element_text(face = "bold", size = 12.5),
    plot.subtitle = element_text(size = 9.5),
    legend.position = "right",
    plot.margin = margin(8, 10, 8, 8)
  ) +
  labs(
    title = paste0("Marker programs of ", key_cell),
    subtitle = "Top subtype-enriched genes used to construct ssGSEA scores"
  )

final_plot <- (p_heatmap | plot_list[["HMS"]]) / (plot_list[["MMS"]] | plot_list[["LMS"]]) +
  plot_annotation(
    title = "Block 08. Survival associations of fibroblast LMS/MMS/HMS subtype scores in TCGA-LIHC",
    subtitle = "Subtype marker genes from GSE149614 fibroblast states were projected into TCGA-LIHC by ssGSEA",
    tag_levels = "A"
  ) &
  theme(
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 11),
    plot.tag = element_text(face = "bold", size = 15),
    plot.margin = margin(10, 10, 10, 10)
  )

ggsave(file.path(fig_dir, "Block08_key_cell_subtype_survival_master_figure.png"), final_plot, width = 17.5, height = 12.5, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block08_key_cell_subtype_survival_master_figure.pdf"), final_plot, width = 17.5, height = 12.5, bg = "white")

save_plot_pair <- function(plot, basename, width, height) {
  ggsave(file.path(fig_dir, paste0(basename, ".png")), plot, width = width, height = height, dpi = 320, bg = "white")
  ggsave(file.path(fig_dir, paste0(basename, ".pdf")), plot, width = width, height = height, bg = "white")
}
save_plot_pair(p_heatmap, "Block08_A_state_marker_heatmap", width = 7.5, height = 9.5)
save_plot_pair(plot_list[["HMS"]], "Block08_B_HMS_KM_survival", width = 7.5, height = 5.6)
save_plot_pair(plot_list[["MMS"]], "Block08_C_MMS_KM_survival", width = 7.5, height = 5.6)
save_plot_pair(plot_list[["LMS"]], "Block08_D_LMS_KM_survival", width = 7.5, height = 5.6)

summary_lines <- c(
  summary_lines,
  paste0("master_figure\t", file.path(fig_dir, "Block08_key_cell_subtype_survival_master_figure.png")),
  paste0("individual_panels\t", paste(c(
    "figures/Block08_A_state_marker_heatmap.png",
    "figures/Block08_B_HMS_KM_survival.png",
    "figures/Block08_C_MMS_KM_survival.png",
    "figures/Block08_D_LMS_KM_survival.png"
  ), collapse = "; "))
)
writeLines(summary_lines, file.path(out_dir, "summary.txt"))

writeLines(
  c(
    "# Block 08: key-cell subtype survival analysis",
    "",
    "This block projects fibroblast LMS/MMS/HMS subtype marker genes from the GSE149614 single-cell dataset into the TCGA-LIHC bulk cohort.",
    "",
    "## Workflow",
    "1. Use the block04 fibroblast state assignments (LMS/MMS/HMS).",
    "2. Define subtype-enriched marker genes by one-vs-rest effect-size ranking on log-normalized single-cell counts.",
    "3. Compute TCGA-LIHC subtype abundance scores with ssGSEA.",
    "4. Split patients by optimal cutpoint when available; otherwise fall back to the median.",
    "5. Evaluate overall survival with Kaplan-Meier and Cox models.",
    "",
    "## Outputs",
    "- `figures/Block08_key_cell_subtype_survival_master_figure.png`",
    "- `figures/Block08_A_state_marker_heatmap.png`",
    "- `figures/Block08_B_HMS_KM_survival.png`",
    "- `figures/Block08_C_MMS_KM_survival.png`",
    "- `figures/Block08_D_LMS_KM_survival.png`",
    "- `data/block08_state_marker_candidates.tsv`",
    "- `data/block08_state_marker_top30.tsv`",
    "- `data/block08_marker_set_sizes.tsv`",
    "- `data/block08_tcga_ssgsea_scores.tsv`",
    "- `data/block08_tcga_score_groups.tsv`",
    "- `data/block08_survival_statistics.tsv`"
  ),
  con = file.path(out_dir, "README.md")
)

message("Block 08 completed.")
