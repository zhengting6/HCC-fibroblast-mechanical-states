#!/usr/bin/env Rscript
# Block28: Seurat SpatialFeaturePlot for Block15 prognostic genes in all slices.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
})

proj_dir <- "."
setwd(proj_dir)

out_dir <- "results/block28_gene_expression_distribution"
fig_dir <- file.path(out_dir, "figures")
data_dir <- file.path(out_dir, "data")
spatial_dir <- file.path(out_dir, "spatial")
seurat_spatial_dir <- file.path(out_dir, "spatial_seurat")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(spatial_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(seurat_spatial_dir, showWarnings = FALSE, recursive = TRUE)

gene_table <- read.delim(
  "results/block15_101_machine_learning/data/block15_final_model_features.tsv",
  stringsAsFactors = FALSE
)
PG <- as.character(gene_table$gene_symbol)

rds_dir <- "results/block09_spatial_qc_clustering/data/spatial_seurat_objects"
rds_files <- sort(list.files(rds_dir, pattern = "_spatial_seurat_object\\.rds$", full.names = TRUE))
if (length(rds_files) == 0) {
  stop("No Block09 spatial Seurat RDS files found.")
}

cat("Block28 Seurat SpatialFeaturePlot\n")
cat("Block15 prognostic genes:", paste(PG, collapse = ", "), "\n")
cat("Spatial slices:", length(rds_files), "\n")

safe_get_data <- function(sp, assay) {
  tryCatch(
    GetAssayData(sp, assay = assay, layer = "data"),
    error = function(e) GetAssayData(sp, assay = assay, slot = "data")
  )
}

condition_from_slice <- function(slice_name) {
  if (grepl("N$", slice_name)) {
    "Control"
  } else {
    "HCC"
  }
}

summary_rows <- list()
expression_rows <- list()
gene_plot_lists <- setNames(vector("list", length(PG)), PG)
total_spots <- 0L

for (rds_file in rds_files) {
  sp <- readRDS(rds_file)
  slice_name <- sub("_spatial_seurat_object\\.rds$", "", basename(rds_file))
  assay <- if ("SCT" %in% Assays(sp)) "SCT" else DefaultAssay(sp)
  DefaultAssay(sp) <- assay
  image_name <- Images(sp)[1]
  pg_present <- PG[PG %in% rownames(sp[[assay]])]
  if (length(pg_present) == 0) {
    warning("No Block15 prognostic genes found in ", slice_name)
    next
  }

  cat("  ", slice_name, ": ", ncol(sp), " spots, assay=", assay, ", genes=",
      paste(pg_present, collapse = ","), "\n", sep = "")

  p_combined <- SpatialFeaturePlot(
    sp,
    features = pg_present,
    images = image_name,
    pt.size.factor = 1.6,
    alpha = c(0.1, 1),
    image.alpha = 0.5,
    ncol = 2,
    combine = TRUE
  ) &
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 11),
      legend.position = "right"
    )

  ggsave(
    file.path(seurat_spatial_dir, paste0("Fig28_SeuratSpatialFeature_", slice_name, "_combined.png")),
    p_combined, width = 10, height = 8, dpi = 300
  )
  ggsave(
    file.path(seurat_spatial_dir, paste0("Fig28_SeuratSpatialFeature_", slice_name, "_combined.pdf")),
    p_combined, width = 10, height = 8
  )

  data_mat <- safe_get_data(sp, assay)
  coords <- GetTissueCoordinates(sp, image = image_name)
  coords$spot_id <- rownames(coords)
  meta <- sp@meta.data
  meta$spot_id <- rownames(meta)

  expr_df <- as.data.frame(t(as.matrix(data_mat[pg_present, colnames(sp), drop = FALSE])))
  colnames(expr_df) <- paste0(pg_present, "_", assay, "_data")
  expr_df$spot_id <- rownames(expr_df)

  merged <- coords %>%
    left_join(meta, by = "spot_id") %>%
    left_join(expr_df, by = "spot_id")
  merged$slice <- slice_name
  merged$condition <- condition_from_slice(slice_name)
  expression_rows[[slice_name]] <- merged
  total_spots <- total_spots + nrow(merged)

  row <- data.frame(
    slice = slice_name,
    condition = condition_from_slice(slice_name),
    assay = assay,
    image = image_name,
    n_spots = ncol(sp),
    stringsAsFactors = FALSE
  )
  for (gene in PG) {
    col_name <- paste0(gene, "_", assay, "_data")
    if (col_name %in% colnames(merged)) {
      vals <- merged[[col_name]]
      row[[paste0(gene, "_mean_", assay, "_data")]] <- mean(vals, na.rm = TRUE)
      row[[paste0(gene, "_pct_detected")]] <- 100 * mean(vals > 0, na.rm = TRUE)
    } else {
      row[[paste0(gene, "_mean_", assay, "_data")]] <- NA_real_
      row[[paste0(gene, "_pct_detected")]] <- NA_real_
    }
  }
  summary_rows[[slice_name]] <- row

  for (gene in pg_present) {
    p_gene <- SpatialFeaturePlot(
      sp,
      features = gene,
      images = image_name,
      pt.size.factor = 1.6,
      alpha = c(0.1, 1),
      image.alpha = 0.5,
      combine = TRUE
    ) +
      ggtitle(paste(slice_name, gene)) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
        legend.position = "right"
      )

    ggsave(
      file.path(seurat_spatial_dir, paste0("Fig28_SeuratSpatialFeature_", slice_name, "_", gene, ".png")),
      p_gene, width = 5.5, height = 4.8, dpi = 300
    )
    ggsave(
      file.path(seurat_spatial_dir, paste0("Fig28_SeuratSpatialFeature_", slice_name, "_", gene, ".pdf")),
      p_gene, width = 5.5, height = 4.8
    )
    gene_plot_lists[[gene]][[slice_name]] <- p_gene
  }
}

spatial_expression <- bind_rows(expression_rows)
slice_summary <- bind_rows(summary_rows)

write.table(
  spatial_expression,
  file.path(data_dir, "block28_seurat_spatialfeatureplot_expression.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)
write.table(
  slice_summary,
  file.path(data_dir, "block28_seurat_spatialfeatureplot_slice_summary.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

for (gene in names(gene_plot_lists)) {
  plots <- gene_plot_lists[[gene]]
  if (length(plots) == 0) {
    next
  }
  p_all <- wrap_plots(plots, ncol = 3) +
    plot_annotation(title = paste0(gene, " Seurat SpatialFeaturePlot across all slices")) &
    theme(plot.title = element_text(face = "bold", hjust = 0.5))
  ggsave(
    file.path(spatial_dir, paste0("Fig28_SeuratSpatialFeature_", gene, "_all_slices.png")),
    p_all, width = 15, height = 16, dpi = 250
  )
  ggsave(
    file.path(spatial_dir, paste0("Fig28_SeuratSpatialFeature_", gene, "_all_slices.pdf")),
    p_all, width = 15, height = 16
  )
}

sink(file.path(out_dir, "summary_spatial.txt"))
cat("method\tSeurat SpatialFeaturePlot\n")
cat("data_source\tBlock09 spatial Seurat objects, all available HRA000437 slices\n")
cat("n_slices\t", length(unique(slice_summary$slice)), "\n", sep = "")
cat("n_spots\t", total_spots, "\n", sep = "")
cat("final_prognostic_genes\t", paste(PG, collapse = ","), "\n", sep = "")
cat("assay_policy\tSCT assay when available, otherwise object default assay\n")
cat("slice_summary\t", file.path(data_dir, "block28_seurat_spatialfeatureplot_slice_summary.tsv"), "\n", sep = "")
cat("expression_table\t", file.path(data_dir, "block28_seurat_spatialfeatureplot_expression.tsv"), "\n", sep = "")
cat("figure_dir\t", seurat_spatial_dir, "\n", sep = "")
cat("all_slice_gene_figures\t", spatial_dir, "\n", sep = "")
sink()

cat("Done. Seurat SpatialFeaturePlot outputs written to ", seurat_spatial_dir, "\n", sep = "")
