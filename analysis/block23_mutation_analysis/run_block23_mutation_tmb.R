options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(data.table)
  library(maftools)
  library(ggplot2)
  library(patchwork)
  library(png)
  library(grid)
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

set.seed(20260501)

out_dir <- file.path(project_root, "results", "block23_mutation_analysis")
fig_dir <- file.path(out_dir, "figures")
data_dir <- file.path(out_dir, "data")
code_dir <- file.path(out_dir, "code")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(code_dir, recursive = TRUE, showWarnings = FALSE)
unlink(list.files(fig_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE, force = TRUE)
unlink(list.files(data_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE, force = TRUE)

maf_dir <- file.path(project_root, "data", "tcga_lihc", "raw", "lihc_mutation_maf_files")
risk_path <- file.path(project_root, "results", "block15_101_machine_learning", "data", "block15_tcga_risk_scores.tsv")
feature_path <- file.path(project_root, "results", "block15_101_machine_learning", "data", "block15_final_model_features.tsv")

palette_risk <- c("Low" = "#2f7f95", "High" = "#d36b5c")
nonsynonymous_classes <- c(
  "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "Translation_Start_Site",
  "Nonsense_Mutation", "Nonstop_Mutation", "In_Frame_Del", "In_Frame_Ins",
  "Missense_Mutation"
)
exome_size_mb <- 38

theme_block <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = rel(1.18), margin = margin(b = 8)),
      plot.subtitle = element_text(color = "#555555", margin = margin(b = 8)),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "#222222"),
      panel.grid.minor = element_blank(),
      legend.position = "top",
      legend.title = element_text(face = "bold"),
      plot.margin = margin(8, 10, 8, 10)
    )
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

read_one_maf <- function(path) {
  fread(path, sep = "\t", skip = "Hugo_Symbol", data.table = FALSE, showProgress = FALSE)
}

read_tcga_lihc_mafs <- function(maf_dir) {
  maf_files <- sort(list.files(maf_dir, pattern = "\\.maf\\.gz$", recursive = TRUE, full.names = TRUE))
  if (length(maf_files) < 1) {
    stop("No GDC masked MAF files found in: ", maf_dir)
  }
  maf_files <- maf_files[!duplicated(basename(maf_files))]
  maf_list <- lapply(maf_files, read_one_maf)
  maf_merged <- as.data.frame(rbindlist(maf_list, fill = TRUE, use.names = TRUE), stringsAsFactors = FALSE)
  list(data = maf_merged, files = maf_files)
}

save_maftools_png <- function(path, width, height, expr) {
  png(path, width = width, height = height, res = 260)
  on.exit(dev.off(), add = TRUE)
  expr
}

save_maftools_pdf <- function(path, width, height, expr) {
  pdf(path, width = width, height = height, useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)
  expr
}

png_as_plot <- function(path) {
  img <- png::readPNG(path)
  ggplot() +
    annotation_custom(grid::rasterGrob(img, interpolate = TRUE), xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
    coord_cartesian(clip = "off") +
    theme_void()
}

save_zero_mutation_panel <- function(path, gene, mutation_rate) {
  p <- ggplot() +
    annotate("segment", x = 0, xend = 1, y = 0.45, yend = 0.45, linewidth = 8, color = "#9aa7a8", alpha = 0.85) +
    annotate("text", x = 0.5, y = 0.68, label = "No non-synonymous somatic mutation detected", size = 4.2) +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 1), labels = c("0", "protein")) +
    scale_y_continuous(limits = c(0, 1), breaks = NULL) +
    labs(title = paste0(gene, " [Somatic Mutation Rate: ", sprintf("%.2f", mutation_rate), "%]")) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold.italic", hjust = 0, size = 13),
      panel.grid = element_blank(),
      axis.title = element_blank(),
      axis.text.y = element_blank(),
      axis.text.x = element_text(color = "#222222"),
      plot.margin = margin(8, 12, 8, 12)
  )
  ggsave(path, p, width = 6.7, height = 3.2, dpi = 320, bg = "white")
  ggsave(sub("\\.png$", ".pdf", path), p, width = 6.7, height = 3.2, bg = "white")
}

save_lollipop_or_zero <- function(maf_obj, gene, mutation_rate, path) {
  if (mutation_rate <= 0) {
    save_zero_mutation_panel(path, gene, mutation_rate)
    return(invisible(FALSE))
  }
  save_maftools_png(path, width = 2100, height = 1050, {
    lollipopPlot(
      maf = maf_obj,
      gene = gene,
      AACol = "HGVSp_Short",
      showMutationRate = TRUE,
      showLegend = TRUE,
      labelPos = "all",
      repel = FALSE,
      labPosSize = 0.78,
      domainLabelSize = 0.76,
      legendTxtSize = 0.78,
      pointSize = 1.35,
      titleSize = c(1.08, 0.92)
    )
  })
  save_maftools_pdf(sub("\\.png$", ".pdf", path), width = 8.1, height = 4.05, {
    lollipopPlot(
      maf = maf_obj,
      gene = gene,
      AACol = "HGVSp_Short",
      showMutationRate = TRUE,
      showLegend = TRUE,
      labelPos = "all",
      repel = FALSE,
      labPosSize = 0.78,
      domainLabelSize = 0.76,
      legendTxtSize = 0.78,
      pointSize = 1.35,
      titleSize = c(1.08, 0.92)
    )
  })
  invisible(TRUE)
}

risk_df <- read.delim(risk_path, check.names = FALSE)
required_risk_cols <- c("sample_id", "surv_time", "surv_event", "risk_score", "risk_group")
missing_cols <- setdiff(required_risk_cols, colnames(risk_df))
if (length(missing_cols) > 0) {
  stop("block15 risk table is missing columns: ", paste(missing_cols, collapse = ", "))
}
risk_df <- risk_df[!is.na(risk_df$surv_time) & !is.na(risk_df$surv_event) & !is.na(risk_df$risk_score), ]
risk_df$risk_group <- factor(risk_df$risk_group, levels = c("Low", "High"))

feature_df <- read.delim(feature_path, check.names = FALSE)
prognostic_genes <- unique(feature_df$gene_symbol)
if (length(prognostic_genes) < 1) {
  stop("No prognostic genes found in block15_final_model_features.tsv")
}

maf_read <- read_tcga_lihc_mafs(maf_dir)
maf_merged <- maf_read$data
maf_merged$sample_id <- substr(maf_merged$Tumor_Sample_Barcode, 1, 16)
maf_merged <- maf_merged[maf_merged$sample_id %in% risk_df$sample_id, ]
maf_merged$risk_group <- as.character(risk_df$risk_group[match(maf_merged$sample_id, risk_df$sample_id)])
maf_merged$risk_score <- risk_df$risk_score[match(maf_merged$sample_id, risk_df$sample_id)]

write.table(
  maf_merged,
  file.path(data_dir, "block23_tcga_lihc_gdc_masked_maf_merged_for_block15_samples.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

clinical_df <- unique(maf_merged[, c("Tumor_Sample_Barcode", "sample_id", "risk_group", "risk_score")])
clinical_df$surv_time <- risk_df$surv_time[match(clinical_df$sample_id, risk_df$sample_id)]
clinical_df$surv_event <- risk_df$surv_event[match(clinical_df$sample_id, risk_df$sample_id)]

maf_obj <- read.maf(
  maf = maf_merged,
  clinicalData = clinical_df,
  isTCGA = FALSE,
  verbose = FALSE
)

low_tsb <- clinical_df$Tumor_Sample_Barcode[clinical_df$risk_group == "Low"]
high_tsb <- clinical_df$Tumor_Sample_Barcode[clinical_df$risk_group == "High"]
maf_low <- subsetMaf(maf = maf_obj, tsb = low_tsb, mafObj = TRUE)
maf_high <- subsetMaf(maf = maf_obj, tsb = high_tsb, mafObj = TRUE)

onc_colors <- tryCatch(maftools:::get_vcColors(), error = function(e) NULL)
save_maftools_png(file.path(fig_dir, "Block23A_low_risk_top20_oncoplot.png"), width = 3200, height = 2300, {
  oncoplot(
    maf = maf_low,
    top = 20,
    drawRowBar = TRUE,
    drawColBar = TRUE,
    colors = onc_colors,
    clinicalFeatures = "risk_group",
    annotationColor = list(risk_group = palette_risk),
    titleText = "Low-risk tumors: top 20 mutated genes",
    fontSize = 0.85,
    titleFontSize = 1.35
  )
})
save_maftools_pdf(file.path(fig_dir, "Block23A_low_risk_top20_oncoplot.pdf"), width = 12.3, height = 8.85, {
  oncoplot(
    maf = maf_low,
    top = 20,
    drawRowBar = TRUE,
    drawColBar = TRUE,
    colors = onc_colors,
    clinicalFeatures = "risk_group",
    annotationColor = list(risk_group = palette_risk),
    titleText = "Low-risk tumors: top 20 mutated genes",
    fontSize = 0.85,
    titleFontSize = 1.35
  )
})
save_maftools_png(file.path(fig_dir, "Block23B_high_risk_top20_oncoplot.png"), width = 3200, height = 2300, {
  oncoplot(
    maf = maf_high,
    top = 20,
    drawRowBar = TRUE,
    drawColBar = TRUE,
    colors = onc_colors,
    clinicalFeatures = "risk_group",
    annotationColor = list(risk_group = palette_risk),
    titleText = "High-risk tumors: top 20 mutated genes",
    fontSize = 0.85,
    titleFontSize = 1.35
  )
})
save_maftools_pdf(file.path(fig_dir, "Block23B_high_risk_top20_oncoplot.pdf"), width = 12.3, height = 8.85, {
  oncoplot(
    maf = maf_high,
    top = 20,
    drawRowBar = TRUE,
    drawColBar = TRUE,
    colors = onc_colors,
    clinicalFeatures = "risk_group",
    annotationColor = list(risk_group = palette_risk),
    titleText = "High-risk tumors: top 20 mutated genes",
    fontSize = 0.85,
    titleFontSize = 1.35
  )
})

nonsyn_maf <- maf_merged[maf_merged$Variant_Classification %in% nonsynonymous_classes, ]
tmb_counts <- aggregate(
  Hugo_Symbol ~ sample_id + risk_group,
  data = nonsyn_maf,
  FUN = length
)
colnames(tmb_counts)[3] <- "nonsynonymous_mutations"
tmb_df <- merge(
  risk_df[, c("sample_id", "risk_group", "risk_score")],
  tmb_counts,
  by = c("sample_id", "risk_group"),
  all.x = TRUE,
  sort = FALSE
)
tmb_df$nonsynonymous_mutations[is.na(tmb_df$nonsynonymous_mutations)] <- 0
tmb_df$exome_size_mb <- exome_size_mb
tmb_df$TMB <- tmb_df$nonsynonymous_mutations / exome_size_mb
write.table(tmb_df, file.path(data_dir, "block23_tmb_by_sample.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

tmb_p <- wilcox.test(TMB ~ risk_group, data = tmb_df)$p.value
tmb_stats <- do.call(
  rbind,
  lapply(split(tmb_df, tmb_df$risk_group), function(df) {
    data.frame(
      risk_group = as.character(unique(df$risk_group)),
      n = nrow(df),
      median_tmb = median(df$TMB, na.rm = TRUE),
      mean_tmb = mean(df$TMB, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
)
tmb_stats$wilcox_p_high_vs_low <- tmb_p
write.table(tmb_stats, file.path(data_dir, "block23_tmb_summary_by_risk.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

tmb_plot_cap <- as.numeric(quantile(tmb_df$TMB, 0.95, na.rm = TRUE))
tmb_plot_cap <- max(5, ceiling(tmb_plot_cap))
tmb_df$TMB_plot <- pmin(tmb_df$TMB, tmb_plot_cap)
tmb_df$is_tmb_outlier <- tmb_df$TMB > tmb_plot_cap

p_tmb <- ggplot(tmb_df, aes(x = risk_group, y = TMB_plot, fill = risk_group)) +
  geom_violin(width = 0.82, alpha = 0.18, color = NA, trim = TRUE) +
  geom_boxplot(width = 0.34, outlier.shape = NA, linewidth = 0.5, alpha = 0.96) +
  geom_point(
    data = tmb_df[!tmb_df$is_tmb_outlier, ],
    aes(y = TMB_plot),
    position = position_jitter(width = 0.12, height = 0),
    size = 1.05,
    alpha = 0.45,
    color = "#222222"
  ) +
  geom_point(
    data = tmb_df[tmb_df$is_tmb_outlier, ],
    aes(y = TMB_plot),
    position = position_jitter(width = 0.08, height = 0),
    shape = 24,
    size = 2.2,
    alpha = 0.78,
    color = "#222222",
    fill = "#222222"
  ) +
  annotate("segment", x = 1, xend = 2, y = tmb_plot_cap * 0.93, yend = tmb_plot_cap * 0.93, linewidth = 0.35) +
  annotate("segment", x = 1, xend = 1, y = tmb_plot_cap * 0.90, yend = tmb_plot_cap * 0.93, linewidth = 0.35) +
  annotate("segment", x = 2, xend = 2, y = tmb_plot_cap * 0.90, yend = tmb_plot_cap * 0.93, linewidth = 0.35) +
  annotate("text", x = 1.5, y = tmb_plot_cap * 0.96, label = star_label(tmb_p), size = 4.6, fontface = "bold") +
  scale_fill_manual(values = palette_risk) +
  scale_y_continuous(limits = c(0, tmb_plot_cap), breaks = pretty(c(0, tmb_plot_cap), n = 5), expand = expansion(mult = c(0.02, 0.04))) +
  labs(
    title = "Tumor mutational burden by block15 risk group",
    subtitle = paste0("Axis capped at ", tmb_plot_cap, " mutations/Mb; triangles indicate higher outliers"),
    x = NULL,
    y = "TMB (nonsynonymous mutations/Mb)"
  ) +
  theme_block(base_size = 12) +
  theme(legend.position = "none") +
  coord_cartesian(clip = "off")

gene_summary <- unique(nonsyn_maf[, c("Hugo_Symbol", "sample_id", "risk_group")])
group_sizes <- table(risk_df$risk_group)
freq_df <- aggregate(sample_id ~ Hugo_Symbol + risk_group, data = gene_summary, FUN = function(x) length(unique(x)))
colnames(freq_df)[3] <- "mutated_samples"
freq_df$group_n <- as.numeric(group_sizes[as.character(freq_df$risk_group)])
freq_df$mutation_rate <- 100 * freq_df$mutated_samples / freq_df$group_n

top_overall <- aggregate(sample_id ~ Hugo_Symbol, data = gene_summary, FUN = function(x) length(unique(x)))
colnames(top_overall)[2] <- "overall_mutated_samples"
top_overall <- top_overall[order(top_overall$overall_mutated_samples, decreasing = TRUE), ]
top20_genes <- head(top_overall$Hugo_Symbol, 20)
top20_freq <- freq_df[freq_df$Hugo_Symbol %in% top20_genes, ]
top20_freq <- merge(top20_freq, top_overall, by = "Hugo_Symbol", all.x = TRUE)
top20_freq$Hugo_Symbol <- factor(top20_freq$Hugo_Symbol, levels = rev(top20_genes))
write.table(top20_freq, file.path(data_dir, "block23_top20_common_mutation_frequency_by_risk.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

p_top20 <- ggplot(top20_freq, aes(x = mutation_rate, y = Hugo_Symbol, fill = risk_group)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.62) +
  scale_fill_manual(values = palette_risk) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(
    title = "Top 20 common somatic mutations by risk group",
    x = "Mutation frequency (%)",
    y = NULL,
    fill = "Risk group"
  ) +
  theme_block(base_size = 12) +
  theme(panel.grid.major.y = element_blank())

prog_tbl <- data.frame(
  gene_symbol = prognostic_genes,
  stringsAsFactors = FALSE
)
prog_tbl$mutated_samples <- vapply(prog_tbl$gene_symbol, function(gene) {
  length(unique(gene_summary$sample_id[gene_summary$Hugo_Symbol == gene]))
}, integer(1))
prog_tbl$total_samples <- nrow(risk_df)
prog_tbl$mutation_rate <- 100 * prog_tbl$mutated_samples / prog_tbl$total_samples
prog_tbl$low_mutated_samples <- vapply(prog_tbl$gene_symbol, function(gene) {
  length(unique(gene_summary$sample_id[gene_summary$Hugo_Symbol == gene & gene_summary$risk_group == "Low"]))
}, integer(1))
prog_tbl$high_mutated_samples <- vapply(prog_tbl$gene_symbol, function(gene) {
  length(unique(gene_summary$sample_id[gene_summary$Hugo_Symbol == gene & gene_summary$risk_group == "High"]))
}, integer(1))
prog_tbl$low_mutation_rate <- 100 * prog_tbl$low_mutated_samples / as.numeric(group_sizes[["Low"]])
prog_tbl$high_mutation_rate <- 100 * prog_tbl$high_mutated_samples / as.numeric(group_sizes[["High"]])
prog_tbl <- prog_tbl[order(prog_tbl$mutation_rate, decreasing = TRUE), ]
write.table(prog_tbl, file.path(data_dir, "block23_prognostic_gene_somatic_mutation_rate.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

lollipop_paths <- setNames(
  file.path(fig_dir, paste0("Block23E_", prog_tbl$gene_symbol, "_prognostic_gene_lollipop.png")),
  prog_tbl$gene_symbol
)
for (gene in prog_tbl$gene_symbol) {
  save_lollipop_or_zero(
    maf_obj = maf_obj,
    gene = gene,
    mutation_rate = prog_tbl$mutation_rate[match(gene, prog_tbl$gene_symbol)],
    path = lollipop_paths[[gene]]
  )
}
p_prog <- wrap_plots(lapply(lollipop_paths, png_as_plot), ncol = 2) +
  plot_annotation(
    title = "Somatic mutation rate and protein-position distribution of block15 prognostic genes",
    theme = theme(plot.title = element_text(face = "bold", size = 14, hjust = 0.01))
  )

ggsave(file.path(fig_dir, "Block23C_tmb_by_risk_group.png"), p_tmb, width = 5.8, height = 5.1, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block23C_tmb_by_risk_group.pdf"), p_tmb, width = 5.8, height = 5.1, bg = "white")
ggsave(file.path(fig_dir, "Block23D_top20_common_mutation_frequency.png"), p_top20, width = 8.2, height = 6.4, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block23D_top20_common_mutation_frequency.pdf"), p_top20, width = 8.2, height = 6.4, bg = "white")
ggsave(file.path(fig_dir, "Block23E_prognostic_gene_lollipop_panel.png"), p_prog, width = 13.5, height = 6.8, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block23E_prognostic_gene_lollipop_panel.pdf"), p_prog, width = 13.5, height = 6.8, bg = "white")

master <- (
  png_as_plot(file.path(fig_dir, "Block23A_low_risk_top20_oncoplot.png")) |
    png_as_plot(file.path(fig_dir, "Block23B_high_risk_top20_oncoplot.png"))
) / (p_tmb | p_top20) / p_prog +
  plot_layout(heights = c(1.35, 1, 0.78)) +
  plot_annotation(
    title = "Block 23. Mutation burden and somatic mutation landscape in block15 risk groups",
    tag_levels = "A",
    theme = theme(
      plot.title = element_text(face = "bold", size = 18, hjust = 0.01),
      plot.tag = element_text(face = "bold", size = 15)
    )
  )
ggsave(file.path(fig_dir, "Block23_master_figure.png"), master, width = 15.8, height = 15.6, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block23_master_figure.pdf"), master, width = 15.8, height = 15.6, bg = "white")
invisible(file.copy(file.path(fig_dir, "Block23_master_figure.png"), file.path(fig_dir, "Block23_master_clean.png"), overwrite = TRUE))
invisible(file.copy(file.path(fig_dir, "Block23_master_figure.pdf"), file.path(fig_dir, "Block23_master_clean.pdf"), overwrite = TRUE))

panel_aliases <- data.frame(
  source = c(
    "Block23A_low_risk_top20_oncoplot",
    "Block23B_high_risk_top20_oncoplot",
    "Block23C_tmb_by_risk_group",
    "Block23D_top20_common_mutation_frequency",
    "Block23E_prognostic_gene_lollipop_panel"
  ),
  alias = c(
    "Block23_panel_A_low_risk_top20_oncoplot",
    "Block23_panel_B_high_risk_top20_oncoplot",
    "Block23_panel_C_tmb_by_risk_group",
    "Block23_panel_D_top20_common_mutation_frequency",
    "Block23_panel_E_prognostic_gene_lollipop_panel"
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

top_low <- getGeneSummary(maf_low)
top_high <- getGeneSummary(maf_high)

writeLines(
  c(
    paste("maf_source", "TCGA-LIHC GDC masked somatic MAF bundle", sep = "\t"),
    paste("n_input_maf_files", length(maf_read$files), sep = "\t"),
    paste("n_training_samples_block15", nrow(risk_df), sep = "\t"),
    paste("n_matched_mutation_samples", length(unique(maf_merged$sample_id)), sep = "\t"),
    paste("n_mutation_rows_matched", nrow(maf_merged), sep = "\t"),
    paste("low_risk_samples", sum(risk_df$risk_group == "Low"), sep = "\t"),
    paste("high_risk_samples", sum(risk_df$risk_group == "High"), sep = "\t"),
    paste("median_tmb_low", signif(median(tmb_df$TMB[tmb_df$risk_group == "Low"], na.rm = TRUE), 5), sep = "\t"),
    paste("median_tmb_high", signif(median(tmb_df$TMB[tmb_df$risk_group == "High"], na.rm = TRUE), 5), sep = "\t"),
    paste("tmb_wilcox_p", signif(tmb_p, 5), sep = "\t"),
    paste("top20_common_mutation_genes", paste(top20_genes, collapse = ","), sep = "\t"),
    paste("top_mut_low", paste(head(top_low$Hugo_Symbol, 5), collapse = ","), sep = "\t"),
    paste("top_mut_high", paste(head(top_high$Hugo_Symbol, 5), collapse = ","), sep = "\t"),
    paste("prognostic_genes", paste(prognostic_genes, collapse = ","), sep = "\t"),
    paste("prognostic_gene_mutation_rates", paste(paste0(prog_tbl$gene_symbol, "=", sprintf("%.2f%%", prog_tbl$mutation_rate)), collapse = ","), sep = "\t"),
    paste("master_figure", file.path(fig_dir, "Block23_master_figure.png"), sep = "\t"),
    paste("individual_panels", paste(paste0(panel_aliases$alias, ".png/.pdf"), collapse = ","), sep = "\t")
  ),
  con = file.path(out_dir, "summary.txt")
)

writeLines(
  c(
    "# Block23 mutation and TMB analysis",
    "",
    "This block follows the Block 23 analysis specification: TCGA-LIHC somatic mutation/TMB analysis by the block15 low/high risk groups, plus somatic mutation rates for the block15 prognostic genes.",
    "",
    paste0("Block15 genes used: ", paste(prognostic_genes, collapse = ", ")),
    paste0("Risk-score input: ", risk_path),
    paste0("Mutation input: ", maf_dir),
    "",
    "Main outputs:",
    "- figures/Block23_master_figure.png and .pdf",
    "- figures/Block23_panel_A_low_risk_top20_oncoplot.png and .pdf",
    "- figures/Block23_panel_B_high_risk_top20_oncoplot.png and .pdf",
    "- figures/Block23_panel_C_tmb_by_risk_group.png and .pdf",
    "- figures/Block23_panel_D_top20_common_mutation_frequency.png and .pdf",
    "- figures/Block23_panel_E_prognostic_gene_lollipop_panel.png and .pdf",
    "- figures/Block23E_<gene>_prognostic_gene_lollipop.png and .pdf",
    "- data/block23_tmb_by_sample.tsv",
    "- data/block23_tmb_summary_by_risk.tsv",
    "- data/block23_top20_common_mutation_frequency_by_risk.tsv",
    "- data/block23_prognostic_gene_somatic_mutation_rate.tsv"
  ),
  con = file.path(out_dir, "README.md")
)

if (length(script_file) == 1) {
  script_source <- normalizePath(sub("^--file=", "", script_file), mustWork = TRUE)
  script_target <- normalizePath(file.path(code_dir, "run_block23_mutation_tmb.R"), mustWork = FALSE)
  if (!identical(script_source, script_target)) {
    invisible(file.copy(script_source, script_target, overwrite = TRUE))
  }
}
