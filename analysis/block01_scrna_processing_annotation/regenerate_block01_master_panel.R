#!/usr/bin/env Rscript
# Regenerate the Block01 master panel from completed Seurat outputs.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

build_log_normalized_marker_dotplot <- function(seurat_obj, features, group_col = "celltype") {
  expr_data <- GetAssayData(seurat_obj, assay = "RNA", layer = "data")
  features <- unique(features[features %in% rownames(expr_data)])
  groups <- factor(seurat_obj@meta.data[[group_col]])
  if (length(features) == 0) stop("No marker features are present in the RNA assay.")
  dot_rows <- list()
  for (group in levels(groups)) {
    cells <- colnames(seurat_obj)[groups == group]
    for (feature in features) {
      values <- as.numeric(expr_data[feature, cells, drop = TRUE])
      dot_rows[[length(dot_rows) + 1]] <- data.frame(
        CellType = group,
        Gene = feature,
        avg_log_normalized_expression = mean(values),
        pct_expressed = mean(values > 0) * 100,
        stringsAsFactors = FALSE
      )
    }
  }
  dot_df <- do.call(rbind, dot_rows)
  dot_df$Gene <- factor(dot_df$Gene, levels = features)
  dot_df$CellType <- factor(dot_df$CellType, levels = levels(groups))
  plot <- ggplot(dot_df, aes(x = Gene, y = CellType)) +
    geom_point(aes(size = pct_expressed, color = avg_log_normalized_expression)) +
    scale_color_viridis_c(option = "magma", name = "Mean log-normalized\nRNA expression") +
    scale_size(range = c(0.4, 6), limits = c(0, 100), name = "Expressing cells (%)") +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8)) +
    labs(x = NULL, y = NULL, title = "Canonical marker expression across annotated cell types")
  list(plot = plot, data = dot_df)
}

build_composition_outputs <- function(seurat_obj) {
  meta <- seurat_obj@meta.data
  sample_site <- meta %>%
    mutate(sample = as.character(sample), site = as.character(site)) %>%
    distinct(sample, site)
  cell_props <- prop.table(table(meta$sample, meta$celltype), margin = 1)
  cell_props_df <- as.data.frame(cell_props)
  colnames(cell_props_df) <- c("Sample", "CellType", "Proportion")
  cell_props_df <- cell_props_df %>%
    left_join(sample_site, by = c("Sample" = "sample")) %>%
    rename(Site = site)

  site_props <- prop.table(table(meta$site, meta$celltype), margin = 1)
  site_props_df <- as.data.frame(site_props)
  colnames(site_props_df) <- c("Site", "CellType", "Proportion")

  site_levels <- c("Normal", "Tumor", "PVTT", "Lymph")
  cell_props_df$Site <- factor(cell_props_df$Site, levels = intersect(site_levels, unique(cell_props_df$Site)))
  site_stats <- lapply(split(cell_props_df, cell_props_df$CellType), function(df) {
    df <- df[!is.na(df$Site), , drop = FALSE]
    n_sites <- length(unique(df$Site))
    if (n_sites < 2) {
      return(data.frame(CellType = unique(df$CellType), test = "Kruskal-Wallis", p_value = NA_real_, stringsAsFactors = FALSE))
    }
    kt <- kruskal.test(Proportion ~ Site, data = df)
    data.frame(CellType = unique(df$CellType), test = "Kruskal-Wallis", p_value = kt$p.value, stringsAsFactors = FALSE)
  }) %>% bind_rows()
  site_stats$p_adj_BH <- p.adjust(site_stats$p_value, method = "BH")

  pairwise_stats <- lapply(split(cell_props_df, cell_props_df$CellType), function(df) {
    df <- df[!is.na(df$Site), , drop = FALSE]
    sites <- sort(unique(as.character(df$Site)))
    if (length(sites) < 2) return(NULL)
    out <- list()
    for (pair in combn(sites, 2, simplify = FALSE)) {
      x <- df$Proportion[df$Site == pair[1]]
      y <- df$Proportion[df$Site == pair[2]]
      p <- if (length(x) > 0 && length(y) > 0) {
        suppressWarnings(wilcox.test(x, y, exact = FALSE)$p.value)
      } else {
        NA_real_
      }
      out[[length(out) + 1]] <- data.frame(
        CellType = unique(df$CellType),
        group1 = pair[1],
        group2 = pair[2],
        test = "Wilcoxon rank-sum",
        p_value = p,
        stringsAsFactors = FALSE
      )
    }
    bind_rows(out)
  }) %>% bind_rows()
  if (nrow(pairwise_stats) > 0) {
    pairwise_stats$p_adj_BH <- ave(pairwise_stats$p_value, pairwise_stats$CellType, FUN = function(x) p.adjust(x, method = "BH"))
  }

  list(sample = cell_props_df, site = site_props_df, site_stats = site_stats, pairwise_stats = pairwise_stats)
}

save_plot_pair <- function(plot, basename, width, height, dpi = 300) {
  ggsave(file.path(fig_dir, paste0(basename, ".pdf")), plot, width = width, height = height, dpi = dpi)
  ggsave(file.path(fig_dir, paste0(basename, ".png")), plot, width = width, height = height, dpi = dpi)
}

find_project_root <- function() {
  frame_files <- unlist(lapply(sys.frames(), function(frame) {
    file <- frame$ofile
    if (is.null(file)) character(0) else file
  }), use.names = FALSE)
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  starts <- c(
    Sys.getenv("LIHC_PROJECT_ROOT", ""),
    if (length(file_arg) > 0) sub("^--file=", "", file_arg[[1]]) else character(0),
    frame_files,
    getwd(),
    "."
  )
  for (start in starts[nzchar(starts)]) {
    cur <- normalizePath(if (dir.exists(start)) start else dirname(start), mustWork = TRUE)
    repeat {
      if (dir.exists(file.path(cur, "analysis")) && dir.exists(file.path(cur, "data"))) {
        return(cur)
      }
      parent <- dirname(cur)
      if (identical(parent, cur)) break
      cur <- parent
    }
  }
  stop("Cannot locate the LIHC project root. Run this script from inside the project.", call. = FALSE)
}

proj_dir <- find_project_root()
setwd(proj_dir)

out_dir <- "results/block01_scrna_processing_annotation"
fig_dir <- file.path(out_dir, "figures")
data_dir <- file.path(out_dir, "data")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

so <- readRDS(file.path(data_dir, "block01_seurat_object.rds"))

annotation_evidence_file <- file.path(data_dir, "block01_cluster_annotation_evidence.tsv")
if (file.exists(annotation_evidence_file)) {
  annotation_evidence <- read.delim(annotation_evidence_file, check.names = FALSE, stringsAsFactors = FALSE)
  if ("annotation_source" %in% colnames(annotation_evidence)) {
    singler_complete <- "singler_label" %in% colnames(annotation_evidence) &&
      any(!is.na(annotation_evidence$singler_label) & annotation_evidence$singler_label != "")
    annotation_evidence$annotation_source <- ifelse(
      !is.na(annotation_evidence$celltype_geo) & annotation_evidence$celltype_geo != "",
      if (singler_complete) {
        "GEO_curated_label_with_SingleR_and_CellMarker_marker_evidence"
      } else {
        "GEO_curated_label_with_CellMarker_marker_evidence; SingleR_not_used_for_final_label"
      },
      if (singler_complete) {
        "SingleR_label_with_CellMarker_marker_evidence"
      } else {
        "CellMarker_marker_evidence; SingleR_not_used_for_final_label"
      }
    )
    write.table(annotation_evidence, annotation_evidence_file, sep = "\t", row.names = FALSE, quote = FALSE)
  }
}

qc_plot_df <- rbind(
  data.frame(site = so$site, metric = "Genes", value = log10(so$nFeature_RNA + 1)),
  data.frame(site = so$site, metric = "UMIs", value = log10(so$nCount_RNA + 1)),
  data.frame(site = so$site, metric = "MT (%)", value = so$percent.mt),
  data.frame(site = so$site, metric = "Hb (%)", value = so$percent.hb)
)
qc_plot_df$metric <- factor(qc_plot_df$metric,
                            levels = c("Genes", "UMIs", "MT (%)", "Hb (%)"))
p_qc <- ggplot(qc_plot_df, aes(x = site, y = value, fill = site)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.2) +
  geom_boxplot(width = 0.12, outlier.size = 0.1, linewidth = 0.2, alpha = 0.45) +
  facet_wrap(~metric, scales = "free_y", nrow = 1) +
  labs(x = NULL, y = "log10(count + 1) or percent", title = "QC metrics after standard filtering") +
  theme_bw(base_size = 10) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 25, hjust = 1),
    strip.background = element_rect(fill = "grey95", color = "grey80")
  )

top10_hvg <- head(VariableFeatures(so), 10)
p_hvg <- LabelPoints(plot = VariableFeaturePlot(so), points = top10_hvg, repel = TRUE) +
  ggtitle("Highly variable genes (top 2,000)")

p_elbow <- ElbowPlot(so, ndims = min(50, length(so[["pca"]]@stdev))) +
  ggtitle("PCA elbow plot")

if ("JackStraw" %in% slotNames(so[["pca"]]) || file.exists(file.path(data_dir, "block01_jackstraw_pc_significance.tsv"))) {
  p_js <- tryCatch(
    JackStrawPlot(so, dims = 1:min(40, length(so[["pca"]]@stdev))) + ggtitle("JackStraw PC significance"),
    error = function(e) NULL
  )
} else {
  p_js <- NULL
}

p_umap_sample <- DimPlot(so, reduction = "umap", group.by = "sample") +
  ggtitle("UMAP by sample") +
  guides(color = guide_legend(override.aes = list(size = 3), ncol = 2))
p_umap_cluster <- DimPlot(so, reduction = "umap", group.by = "seurat_clusters", label = TRUE, repel = TRUE) +
  ggtitle("UMAP by cluster") +
  guides(color = guide_legend(override.aes = list(size = 3), ncol = 2))
p_umap_ct <- DimPlot(so, reduction = "umap", group.by = "celltype", label = TRUE, repel = TRUE) +
  ggtitle("UMAP by cell type") +
  guides(color = guide_legend(override.aes = list(size = 3)))

cellmarker_sets <- list(
  `T/NK` = c("CD3D", "CD3E", "TRAC", "NKG7", "GNLY", "KLRD1"),
  B = c("MS4A1", "CD79A", "CD79B", "MZB1", "JCHAIN"),
  Myeloid = c("LYZ", "LST1", "S100A8", "S100A9", "FCGR3A", "C1QA"),
  Fibroblast = c("COL1A1", "COL1A2", "DCN", "LUM", "ACTA2"),
  Endothelial = c("PECAM1", "VWF", "KDR", "ENG", "CLDN5"),
  Hepatocyte = c("ALB", "APOA1", "APOB", "TTR", "KRT18", "EPCAM")
)
marker_panel_features <- unique(unlist(cellmarker_sets, use.names = FALSE))
marker_panel_features <- marker_panel_features[marker_panel_features %in% rownames(so)]
marker_dot <- build_log_normalized_marker_dotplot(so, marker_panel_features, group_col = "celltype")
p_dot <- marker_dot$plot
write.table(marker_dot$data, file.path(data_dir, "block01_marker_dotplot_log_normalized_expression.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

composition_outputs <- build_composition_outputs(so)
cell_props_df <- composition_outputs$sample
site_props_df <- composition_outputs$site
write.table(cell_props_df, file.path(data_dir, "block01_celltype_sample_composition.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(site_props_df, file.path(data_dir, "block01_site_celltype_composition.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(composition_outputs$site_stats, file.path(data_dir, "block01_celltype_composition_site_kruskal.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(composition_outputs$pairwise_stats, file.path(data_dir, "block01_celltype_composition_site_pairwise_wilcoxon.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

p_sample_props <- ggplot(cell_props_df, aes(x = Sample, y = Proportion, fill = CellType)) +
  geom_bar(stat = "identity", position = "fill") +
  facet_grid(. ~ Site, scales = "free_x", space = "free_x") +
  theme_minimal(base_size = 10) +
  labs(x = "Sample", y = "Proportion", title = "Cell-type composition by sample") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        panel.spacing.x = unit(0.4, "lines"))
p_site_props <- ggplot(site_props_df, aes(x = Site, y = Proportion, fill = CellType)) +
  geom_bar(stat = "identity", position = "fill", width = 0.75) +
  theme_minimal(base_size = 10) +
  labs(x = NULL, y = "Proportion", title = "Cell-type composition by site") +
  theme(legend.position = "right")

fig_master <- (
  p_qc | p_hvg | p_elbow
) / (
  p_umap_sample | p_umap_cluster | p_umap_ct
) / (
  p_dot | p_sample_props
) +
  plot_layout(heights = c(0.95, 1.15, 0.95)) +
  plot_annotation(
    title = "Block 01. GSE149614 single-cell processing and annotation overview",
    subtitle = "Seurat QC, LogNormalize, HVG, PCA/JackStraw, Harmony by sample, resolution 0.2 clustering, GEO metadata labels with marker evidence",
    tag_levels = "A"
  ) &
  theme(plot.tag = element_text(face = "bold", size = 16))

ggsave(file.path(fig_dir, "Block01_scRNA_processing_annotation_master_figure.pdf"),
       fig_master, width = 20, height = 15, dpi = 300)
ggsave(file.path(fig_dir, "Block01_scRNA_processing_annotation_master_figure.png"),
       fig_master, width = 20, height = 15, dpi = 300)
save_plot_pair(p_qc, "Block01_panel_A_QC_violin", width = 16, height = 6)
save_plot_pair(p_hvg, "Block01_panel_B_HVG_top2000", width = 10, height = 6)
save_plot_pair(p_elbow, "Block01_panel_C_PCA_elbow", width = 8, height = 5)
save_plot_pair(p_umap_sample, "Block01_panel_D_UMAP_sample", width = 12, height = 8)
save_plot_pair(p_umap_cluster, "Block01_panel_E_UMAP_clusters_resolution_0.2", width = 10, height = 8)
save_plot_pair(p_umap_ct, "Block01_panel_F_UMAP_celltype", width = 12, height = 8)
save_plot_pair(p_dot, "Block01_panel_G_marker_dotplot_log_normalized_RNA", width = 14, height = 6)
save_plot_pair(p_sample_props, "Block01_panel_H_cell_proportions_by_sample", width = 14, height = 6)
save_plot_pair(p_site_props, "Block01_supplement_cell_proportions_by_site", width = 9, height = 6)
if (!is.null(p_js)) {
  save_plot_pair(p_js, "Block01_supplement_JackStraw", width = 10, height = 6)
}

summary_lines <- c(
  "block\t01_scrna_processing_annotation",
  "data\tGSE149614 (10 HCC + 8 adjacent normal)",
  paste0("n_cells\t", ncol(so)),
  paste0("n_genes\t", nrow(so)),
  "filtering\tnFeature>200, 101<nFeature<6000, MT%<20%, hemoglobin gene%<5%, genes in >=3 cells",
  "normalization\tLogNormalize (10K)",
  paste0("n_hvg\t", length(VariableFeatures(so))),
  "jackstraw_replicates\t20",
  "batch_correction\tHarmony (by sample)",
  "clustering_resolution\t0.2",
  paste0("n_clusters\t", length(unique(so$seurat_clusters))),
  "ndim_used\t40",
  paste0("cell_types\t", paste(unique(so$celltype), collapse = ", ")),
  "annotation_method\tFinal labels use GEO-provided metadata cell types, supported by cluster FindAllMarkers and CellMarker/canonical marker evidence; SingleR is recorded separately and is not claimed as the final source unless completed",
  "singler_status\tfailed_missing_or_incompatible_dependency_in_original_run",
  "marker_thresholds\tlogfc=0.25, min.pct=0.1, only.pos=TRUE",
  "cellmarker_reference\tblock01_cellmarker_reference_genes.tsv",
  "annotation_evidence\tblock01_cluster_annotation_evidence.tsv",
  "marker_dotplot_expression\tRNA assay log-normalized data layer; full marker set, not scaled HVG matrix",
  "composition\tSample-level cell-type proportions plus Tumor/Normal/PVTT/Lymph site comparison statistics",
  "enrichment\tGO BP and KEGG per final cell type when enough marker genes map to ENTREZ IDs",
  "master_panel\tfigures/Block01_scRNA_processing_annotation_master_figure.png",
  "individual_panels\tfigures/Block01_panel_A_QC_violin.png; figures/Block01_panel_B_HVG_top2000.png; figures/Block01_panel_C_PCA_elbow.png; figures/Block01_panel_D_UMAP_sample.png; figures/Block01_panel_E_UMAP_clusters_resolution_0.2.png; figures/Block01_panel_F_UMAP_celltype.png; figures/Block01_panel_G_marker_dotplot_log_normalized_RNA.png; figures/Block01_panel_H_cell_proportions_by_sample.png",
  "supplement_figures\tfigures/Block01_supplement_JackStraw.png; figures/Block01_supplement_cell_proportions_by_site.png"
)
writeLines(summary_lines, file.path(out_dir, "summary.txt"))

cat("Regenerated Block01 master panel.\n")
