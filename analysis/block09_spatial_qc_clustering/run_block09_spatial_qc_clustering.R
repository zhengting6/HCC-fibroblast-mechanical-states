#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

set.seed(20260508)

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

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
setwd(project_root)

processed_dir <- file.path(project_root, "data", "spatial_hcc_hra000437", "processed")
out_dir <- file.path(project_root, "results", "block09_spatial_qc_clustering")
results_dir <- file.path(out_dir, "results")
figures_dir <- file.path(out_dir, "figures")
data_dir <- file.path(out_dir, "data")
code_dir <- file.path(out_dir, "code")
object_dir <- file.path(data_dir, "spatial_seurat_objects")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(code_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)

if (!dir.exists(processed_dir)) {
  stop("Missing spatial processed directory: ", processed_dir, call. = FALSE)
}

sample_dirs <- list.dirs(processed_dir, recursive = FALSE, full.names = TRUE)
sample_names <- basename(sample_dirs)
sample_names <- sample_names[grepl("^HCC-[1-4][LNT]$", sample_names)]
sample_names <- sort(sample_names)
if (length(sample_names) != 12) {
  stop("Expected 12 HRA000437 spatial samples under ", processed_dir, "; found: ", paste(sample_names, collapse = ", "), call. = FALSE)
}

sample_env <- Sys.getenv("BLOCK09_SAMPLES", "")
if (nzchar(sample_env)) {
  requested <- trimws(strsplit(sample_env, ",", fixed = TRUE)[[1]])
  sample_names <- sample_names[sample_names %in% requested]
}
if (length(sample_names) == 0) stop("No Block09 samples selected.", call. = FALSE)

parse_sample <- function(sample_name) {
  m <- regmatches(sample_name, regexec("^HCC-([0-9]+)([LNT])$", sample_name))[[1]]
  data.table(
    sample = sample_name,
    patient = as.integer(m[2]),
    site_code = m[3],
    site = fifelse(m[3] == "N", "AdjacentNormal", fifelse(m[3] == "T", "Tumor", "L"))
  )
}

manifest <- rbindlist(lapply(sample_names, parse_sample))
manifest[, source_dir := file.path(processed_dir, sample)]

metrics_summary <- rbindlist(lapply(seq_len(nrow(manifest)), function(i) {
  sample_name <- manifest$sample[i]
  metric_path <- file.path(manifest$source_dir[i], "metrics_summary.csv")
  if (!file.exists(metric_path)) return(NULL)
  dt <- fread(metric_path)
  values <- as.list(dt[1])
  data.table(
    sample = sample_name,
    spots_under_tissue = suppressWarnings(as.integer(gsub(",", "", values[["Estimated Number of Cells"]]))),
    median_genes_per_spot = suppressWarnings(as.numeric(gsub(",", "", values[["Median Genes per Cell"]]))),
    median_umi_per_spot = suppressWarnings(as.numeric(gsub(",", "", values[["Median UMI Counts per Cell"]]))),
    total_genes_detected = suppressWarnings(as.integer(gsub(",", "", values[["Total Genes Detected"]]))),
    fraction_reads_in_spots = suppressWarnings(as.numeric(sub("%", "", values[["Fraction Reads in Cells"]])) / 100),
    sequencing_saturation = suppressWarnings(as.numeric(sub("%", "", values[["Sequencing Saturation"]])) / 100)
  )
}), fill = TRUE)
if (nrow(metrics_summary) > 0) {
  manifest <- merge(manifest, metrics_summary, by = "sample", all.x = TRUE, sort = FALSE)
}
fwrite(manifest, file.path(data_dir, "manifest_used.tsv"), sep = "\t")

write_tsv <- function(x, path) {
  fwrite(as.data.table(x), path, sep = "\t")
}

read_spatial_sample <- function(sample_name) {
  sample_dir <- file.path(processed_dir, sample_name)
  h5_path <- file.path(sample_dir, "filtered_feature_bc_matrix.h5")
  spatial_dir <- file.path(sample_dir, "spatial")
  if (!file.exists(h5_path) || !dir.exists(spatial_dir)) {
    stop("Sample ", sample_name, " lacks filtered_feature_bc_matrix.h5 or spatial/ assets.", call. = FALSE)
  }
  Load10X_Spatial(data.dir = sample_dir, filename = "filtered_feature_bc_matrix.h5", slice = sample_name)
}

qc_features <- c("nCount_Spatial", "nFeature_Spatial", "percent.mt")
qc_feature_labels <- c(
  nCount_Spatial = "nCount Spatial",
  nFeature_Spatial = "nFeature Spatial",
  percent.mt = "Mito percent"
)
site_palette <- c("AdjacentNormal" = "#4C78A8", "Tumor" = "#D64F4F", "L" = "#59A14F")
cluster_palette <- grDevices::hcl.colors(30, palette = "Dark 3")
spatial_qc_cols <- c("#1F3B73", "#2A9D8F", "#F2C14E", "#D94F45")

plot_qc_violin <- function(obj, feature, sample_name) {
  values <- FetchData(obj, vars = feature)[, 1]
  ggplot(data.frame(sample = sample_name, value = values), aes(x = sample, y = value)) +
    geom_violin(fill = "#F06C64", color = "#9B2D30", linewidth = 0.25, trim = TRUE, scale = "width") +
    geom_boxplot(width = 0.13, outlier.size = 0.15, fill = "white", color = "#262626", linewidth = 0.25) +
    theme_classic(base_size = 9) +
    theme(
      axis.title.x = element_blank(),
      axis.text.x = element_text(face = "bold", color = "black"),
      plot.title = element_text(face = "bold", size = 10.5),
      plot.margin = margin(4, 4, 4, 4)
    ) +
    labs(title = qc_feature_labels[[feature]], y = qc_feature_labels[[feature]])
}

plot_spatial_feature <- function(obj, feature, title = NULL, compact = FALSE) {
  p <- SpatialFeaturePlot(
    obj,
    features = feature,
    image.alpha = 0.58,
    pt.size.factor = ifelse(compact, 1.25, 1.55),
    alpha = c(0.08, 1),
    crop = TRUE
  ) +
    scale_fill_gradientn(colors = spatial_qc_cols) +
    scale_color_gradientn(colors = spatial_qc_cols) +
    ggtitle(title %||% qc_feature_labels[[feature]]) +
    theme(
      plot.title = element_text(face = "bold", size = ifelse(compact, 9.5, 10.5), hjust = 0.5),
      legend.position = "top",
      legend.title = element_text(size = 7),
      legend.text = element_text(size = 6),
      plot.margin = margin(4, 4, 4, 4)
    )
  p
}

plot_elbow_from_table <- function(sample_name, compact = FALSE) {
  pca_path <- file.path(results_dir, sample_name, "pca_standard_deviation.tsv")
  pca_sd <- fread(pca_path)
  ggplot(pca_sd[PC <= 30], aes(PC, stdev)) +
    geom_line(color = "#343A40", linewidth = 0.45) +
    geom_point(color = "#111111", size = ifelse(compact, 0.85, 1.2)) +
    theme_classic(base_size = ifelse(compact, 8.5, 9.5)) +
    theme(
      plot.title = element_text(face = "bold", size = ifelse(compact, 9.5, 10.5)),
      plot.margin = margin(4, 4, 4, 4)
    ) +
    labs(title = paste0(sample_name, " PCA elbow"), x = "PC", y = "Standard deviation")
}

plot_umap_clusters <- function(obj, sample_name, compact = FALSE) {
  umap <- as.data.table(Embeddings(obj, "umap"), keep.rownames = "spot_id")
  coord_cols <- setdiff(names(umap), "spot_id")
  setnames(umap, coord_cols[seq_len(2)], c("UMAP_1", "UMAP_2"))
  umap[, cluster := factor(obj$seurat_clusters[match(spot_id, colnames(obj))])]
  ggplot(umap, aes(UMAP_1, UMAP_2, color = cluster)) +
    geom_point(size = ifelse(compact, 0.28, 0.42), alpha = 0.88) +
    scale_color_manual(values = rep(cluster_palette, length.out = length(levels(umap$cluster))), name = "Cluster") +
    coord_equal() +
    theme_classic(base_size = ifelse(compact, 8.5, 9.5)) +
    theme(
      legend.position = ifelse(compact, "none", "right"),
      plot.title = element_text(face = "bold", size = ifelse(compact, 9.5, 10.5)),
      plot.margin = margin(4, 4, 4, 4)
    ) +
    labs(title = paste0(sample_name, " UMAP clusters"), x = "UMAP 1", y = "UMAP 2")
}

plot_spatial_clusters <- function(obj, sample_name, compact = FALSE) {
  SpatialDimPlot(
    obj,
    group.by = "seurat_clusters",
    label = !compact,
    label.size = ifelse(compact, 2, 2.6),
    image.alpha = 0.58,
    pt.size.factor = ifelse(compact, 1.25, 1.55),
    crop = TRUE
  ) +
    ggtitle(paste0(sample_name, " spatial clusters")) +
    theme(
      plot.title = element_text(face = "bold", size = ifelse(compact, 9.5, 10.5), hjust = 0.5),
      legend.position = ifelse(compact, "none", "right"),
      legend.text = element_text(size = 6),
      legend.title = element_text(size = 7),
      plot.margin = margin(4, 4, 4, 4)
    )
}

save_sample_processing_panel <- function(sample_name, obj = NULL) {
  if (is.null(obj)) {
    obj <- readRDS(file.path(object_dir, paste0(sample_name, "_spatial_seurat_object.rds")))
  }
  sample_figures_dir <- file.path(figures_dir, sample_name)
  dir.create(sample_figures_dir, recursive = TRUE, showWarnings = FALSE)

  top_row <- wrap_plots(
    plot_qc_violin(obj, "nCount_Spatial", sample_name),
    plot_spatial_feature(obj, "nCount_Spatial", "nCount Spatial"),
    plot_qc_violin(obj, "nFeature_Spatial", sample_name),
    plot_spatial_feature(obj, "nFeature_Spatial", "nFeature Spatial"),
    plot_qc_violin(obj, "percent.mt", sample_name),
    plot_spatial_feature(obj, "percent.mt", "Mito percent"),
    ncol = 6,
    widths = c(0.62, 1.18, 0.62, 1.18, 0.62, 1.18)
  )
  bottom_row <- wrap_plots(
    plot_elbow_from_table(sample_name),
    plot_umap_clusters(obj, sample_name),
    plot_spatial_clusters(obj, sample_name),
    ncol = 3,
    widths = c(0.85, 1, 1.15)
  )
  panel <- (top_row / bottom_row) +
    plot_layout(heights = c(1.05, 1)) +
    plot_annotation(
      title = paste0("Block09 ", sample_name, " spatial QC and clustering"),
      subtitle = "QC metrics, SCTransform, PCA, UMAP and FindClusters resolution = 1"
    ) &
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10)
    )
  ggsave(file.path(sample_figures_dir, paste0(sample_name, "_spatial_processing_panel.png")), panel, width = 18, height = 9.5, dpi = 280, bg = "white")
  ggsave(file.path(sample_figures_dir, paste0(sample_name, "_spatial_processing_panel.pdf")), panel, width = 18, height = 9.5, bg = "white")
  invisible(panel)
}

save_block09_master_figure <- function(summary_dt) {
  representative_samples <- c("HCC-1L", "HCC-1N", "HCC-1T")
  representative_samples <- representative_samples[representative_samples %in% summary_dt$sample]
  if (length(representative_samples) < 3) {
    representative_samples <- head(summary_dt$sample, 3)
  }

  sample_rows <- lapply(representative_samples, function(sample_name) {
    obj <- readRDS(file.path(object_dir, paste0(sample_name, "_spatial_seurat_object.rds")))
    wrap_plots(
      plot_spatial_feature(obj, "nCount_Spatial", paste0(sample_name, " nCount"), compact = TRUE),
      plot_spatial_feature(obj, "nFeature_Spatial", paste0(sample_name, " nFeature"), compact = TRUE),
      plot_spatial_feature(obj, "percent.mt", paste0(sample_name, " mito"), compact = TRUE),
      plot_umap_clusters(obj, sample_name, compact = TRUE),
      plot_spatial_clusters(obj, sample_name, compact = TRUE),
      ncol = 5,
      widths = c(1, 1, 1, 0.95, 1.08)
    )
  })
  representative_panel <- Reduce(`/`, sample_rows)

  pca_dt <- rbindlist(lapply(representative_samples, function(sample_name) {
    dt <- fread(file.path(results_dir, sample_name, "pca_standard_deviation.tsv"))
    dt[, sample := sample_name]
    dt[PC <= 30]
  }))
  p_elbow <- ggplot(pca_dt, aes(PC, stdev, color = sample)) +
    geom_line(linewidth = 0.55) +
    geom_point(size = 1) +
    scale_color_manual(values = c("#59A14F", "#4C78A8", "#D64F4F")[seq_along(representative_samples)], name = "Sample") +
    theme_classic(base_size = 10) +
    theme(
      legend.position = "bottom",
      plot.title = element_text(face = "bold", size = 11),
      plot.margin = margin(5, 5, 5, 5)
    ) +
    labs(title = "PCA elbow of representative slices", x = "PC", y = "Standard deviation")

  overview_dt <- melt(
    summary_dt,
    id.vars = c("sample", "site"),
    measure.vars = c("qc_spots", "clusters"),
    variable.name = "metric",
    value.name = "value"
  )
  overview_dt[, metric := factor(metric, levels = c("qc_spots", "clusters"), labels = c("QC spots", "Clusters"))]
  p_overview <- ggplot(overview_dt, aes(sample, value, fill = site)) +
    geom_col(width = 0.72) +
    facet_wrap(~ metric, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = site_palette, name = "Site") +
    theme_bw(base_size = 9.5) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "bottom",
      strip.text = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = 11),
      plot.margin = margin(5, 5, 5, 5)
    ) +
    labs(title = "All 12 slices retained as independent samples", x = NULL, y = NULL)

  bottom_panel <- (p_elbow + p_overview) +
    plot_layout(ncol = 2, widths = c(0.78, 1.22))

  master <- wrap_plots(representative_panel, bottom_panel, ncol = 1, heights = c(3.15, 1)) +
    plot_annotation(
      title = "Block 09. Spatial transcriptome QC and clustering across HRA000437 Visium slices",
      subtitle = "Representative L/N/T slices are shown in the main figure; all 12 independent sample panels are saved separately. SCTransform HVGs = 3000, PCA = 30 PCs, FindClusters resolution = 1",
      tag_levels = "A"
    ) &
    theme(
      plot.title = element_text(face = "bold", size = 16),
      plot.subtitle = element_text(size = 10.5),
      plot.tag = element_text(face = "bold", size = 13),
      plot.margin = margin(8, 8, 8, 8)
    )

  ggsave(file.path(figures_dir, "Block09_spatial_qc_clustering_master_figure.png"), master, width = 18, height = 14.5, dpi = 300, bg = "white")
  ggsave(file.path(figures_dir, "Block09_spatial_qc_clustering_master_figure.pdf"), master, width = 18, height = 14.5, bg = "white")
  invisible(master)
}

plot_only <- Sys.getenv("BLOCK09_PLOT_ONLY", "0") == "1"
if (plot_only) {
  summary_dt <- fread(file.path(results_dir, "block09_spatial_qc_summary.tsv"))
  master_only <- Sys.getenv("BLOCK09_MASTER_ONLY", "0") == "1"
  if (!master_only) {
    for (sample_name in summary_dt$sample) {
      message("Block09 plotting from existing object: ", sample_name)
      save_sample_processing_panel(sample_name)
      gc(verbose = FALSE)
    }
  }
  save_block09_master_figure(summary_dt)
  message("Block09 plot-only update completed: ", figures_dir)
  quit(save = "no", status = 0)
}

run_one_sample <- function(row) {
  sample_name <- row$sample
  message("Block09 spatial QC and clustering: ", sample_name)
  sample_results_dir <- file.path(results_dir, sample_name)
  sample_figures_dir <- file.path(figures_dir, sample_name)
  dir.create(sample_results_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(sample_figures_dir, recursive = TRUE, showWarnings = FALSE)

  obj <- read_spatial_sample(sample_name)
  DefaultAssay(obj) <- "Spatial"
  obj$sample <- sample_name
  obj$patient <- row$patient
  obj$site_code <- row$site_code
  obj$site <- row$site
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")

  before <- as.data.table(obj@meta.data, keep.rownames = "spot_id")
  write_tsv(before, file.path(sample_results_dir, "qc_metrics_before_filter.tsv"))

  keep <- before[
    nFeature_Spatial >= 200 &
      nFeature_Spatial <= 7500 &
      nCount_Spatial >= 1000 &
      nCount_Spatial <= 60000 &
      percent.mt <= 25,
    spot_id
  ]
  obj <- subset(obj, cells = keep)
  after <- as.data.table(obj@meta.data, keep.rownames = "spot_id")
  write_tsv(after, file.path(sample_results_dir, "qc_metrics_after_filter.tsv"))

  obj <- SCTransform(obj, assay = "Spatial", variable.features.n = 3000, verbose = FALSE)
  npcs <- min(30L, ncol(obj) - 1L)
  obj <- RunPCA(obj, assay = "SCT", npcs = npcs, verbose = FALSE)
  obj <- FindNeighbors(obj, reduction = "pca", dims = seq_len(npcs), verbose = FALSE)
  obj <- FindClusters(obj, resolution = 1, verbose = FALSE)
  obj <- RunUMAP(obj, reduction = "pca", dims = seq_len(npcs), verbose = FALSE)

  pca_sd <- data.table(PC = seq_along(obj[["pca"]]@stdev), stdev = obj[["pca"]]@stdev)
  write_tsv(pca_sd, file.path(sample_results_dir, "pca_standard_deviation.tsv"))

  umap <- as.data.table(Embeddings(obj, "umap"), keep.rownames = "spot_id")
  umap <- merge(umap, as.data.table(obj@meta.data, keep.rownames = "spot_id"), by = "spot_id", all.x = TRUE, sort = FALSE)
  write_tsv(umap, file.path(sample_results_dir, "umap_coordinates.tsv"))

  cluster_counts <- as.data.table(obj@meta.data)[, .N, by = seurat_clusters]
  setnames(cluster_counts, "N", "n_spots")
  setorder(cluster_counts, seurat_clusters)
  write_tsv(cluster_counts, file.path(sample_results_dir, "cluster_counts.tsv"))

  saveRDS(obj, file.path(object_dir, paste0(sample_name, "_spatial_seurat_object.rds")))

  p_qc <- (
    VlnPlot(obj, features = "nCount_Spatial", pt.size = 0) + NoLegend() + ggtitle("UMI counts") |
      VlnPlot(obj, features = "nFeature_Spatial", pt.size = 0) + NoLegend() + ggtitle("Detected genes") |
      VlnPlot(obj, features = "percent.mt", pt.size = 0) + NoLegend() + ggtitle("MT percent")
  ) &
    theme(plot.title = element_text(face = "bold", size = 11))
  ggsave(file.path(sample_figures_dir, paste0(sample_name, "_qc_violin.png")), p_qc, width = 12, height = 4, dpi = 240, bg = "white")

  p_spatial <- SpatialDimPlot(obj, label = TRUE, label.size = 3) +
    ggtitle(paste(sample_name, "spatial clusters")) +
    theme(plot.title = element_text(face = "bold", size = 13))
  ggsave(file.path(sample_figures_dir, paste0(sample_name, "_spatial_clusters.png")), p_spatial, width = 7, height = 6, dpi = 260, bg = "white")

  save_sample_processing_panel(sample_name, obj)

  data.table(
    sample = sample_name,
    patient = row$patient,
    site_code = row$site_code,
    site = row$site,
    raw_spots = nrow(before),
    qc_spots = nrow(after),
    removed_spots = nrow(before) - nrow(after),
    clusters = uniqueN(obj$seurat_clusters),
    resolution = 1,
    variable_features = length(VariableFeatures(obj)),
    pcs_used = npcs,
    median_genes_before = median(before$nFeature_Spatial, na.rm = TRUE),
    median_genes_after = median(after$nFeature_Spatial, na.rm = TRUE),
    median_umi_before = median(before$nCount_Spatial, na.rm = TRUE),
    median_umi_after = median(after$nCount_Spatial, na.rm = TRUE),
    median_percent_mt_after = median(after$percent.mt, na.rm = TRUE)
  )
}

summary_list <- vector("list", nrow(manifest))
for (i in seq_len(nrow(manifest))) {
  summary_list[[i]] <- run_one_sample(manifest[i])
  gc(verbose = FALSE)
}

summary_dt <- rbindlist(summary_list)
write_tsv(summary_dt, file.path(results_dir, "block09_spatial_qc_summary.tsv"))

summary_plot_cols <- c(
  "raw_spots", "qc_spots", "clusters",
  "median_genes_after", "median_umi_after", "median_percent_mt_after"
)
summary_dt[, (summary_plot_cols) := lapply(.SD, as.numeric), .SDcols = summary_plot_cols]
summary_long <- melt(
  summary_dt,
  id.vars = c("sample", "patient", "site_code", "site"),
  measure.vars = summary_plot_cols,
  variable.name = "metric",
  value.name = "value",
  variable.factor = FALSE
)
p_summary <- ggplot(summary_long, aes(x = sample, y = value, fill = site)) +
  geom_col(width = 0.72) +
  facet_wrap(~ metric, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = c("AdjacentNormal" = "#4C78A8", "Tumor" = "#D64F4F", "L" = "#59A14F")) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom",
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10.5)
  ) +
  labs(
    title = "Block09 spatial QC across 12 HRA000437 Visium samples",
    subtitle = "SCTransform variable features = 3000, PCA = 30 PCs, FindClusters resolution = 1",
    x = NULL,
    y = NULL,
    fill = "Site"
  )
ggsave(file.path(figures_dir, "Block09_spatial_qc_summary.png"), p_summary, width = 12, height = 10, dpi = 300, bg = "white")
ggsave(file.path(figures_dir, "Block09_spatial_qc_summary.pdf"), p_summary, width = 12, height = 10, bg = "white")

save_block09_master_figure(summary_dt)

writeLines(
  c(
    "# Block09 Spatial QC And Clustering",
    "",
    paste0("Run date: ", Sys.time()),
    paste0("Samples processed: ", paste(summary_dt$sample, collapse = ", ")),
    "",
    "Inputs are read directly from `data/spatial_hcc_hra000437/processed/<sample>`.",
    "",
    "Workflow:",
    "1. Load all 12 HRA000437 processed Visium samples with `Load10X_Spatial`.",
    "2. Compute spot-level QC metrics: nCount_Spatial, nFeature_Spatial, percent.mt.",
    "3. Filter spots with nFeature 200-7500, nCount 1000-60000, percent.mt <= 25.",
    "4. Run SCTransform with 3000 variable features, PCA 30 PCs, FindNeighbors, FindClusters resolution 1, and UMAP.",
    "5. Save per-sample QC tables, UMAP coordinates, cluster counts, Seurat objects, sample panels, a representative master figure, and the 12-sample summary figure.",
    "",
    "Main outputs:",
    "- `results/block09_spatial_qc_summary.tsv`",
    "- `results/<sample>/qc_metrics_after_filter.tsv`",
    "- `results/<sample>/cluster_counts.tsv`",
    "- `data/spatial_seurat_objects/<sample>_spatial_seurat_object.rds`",
    "- `figures/Block09_spatial_qc_clustering_master_figure.png`",
    "- `figures/Block09_spatial_qc_summary.png`",
    "- `figures/<sample>/<sample>_spatial_processing_panel.png`",
    "- `figures/<sample>/<sample>_spatial_clusters.png`"
  ),
  con = file.path(out_dir, "README.md")
)

writeLines(
  c(
    "block\t09_spatial_qc_clustering",
    "status\tcompleted",
    "dataset\tHRA000437 spatial_hcc_hra000437",
    paste0("n_samples\t", nrow(summary_dt)),
    paste0("samples\t", paste(summary_dt$sample, collapse = ",")),
    "method\tSeurat Load10X_Spatial + SCTransform + PCA30 + FindNeighbors + FindClusters_resolution_1 + UMAP",
    paste0("total_qc_spots\t", sum(summary_dt$qc_spots)),
    paste0("master_figure\t", file.path(figures_dir, "Block09_spatial_qc_clustering_master_figure.png")),
    paste0("summary_figure\t", file.path(figures_dir, "Block09_spatial_qc_summary.png"))
  ),
  con = file.path(out_dir, "summary.txt")
)

message("Block09 completed: ", results_dir)
