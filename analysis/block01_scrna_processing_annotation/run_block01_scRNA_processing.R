#!/usr/bin/env Rscript
# Block01: scRNA-seq processing and cell annotation
# ================================================================
# Data: GSE149614 (10 HCC tumor + 8 adjacent normal)
# Steps: QC → Normalize → HVG → PCA → Harmony → Clustering → Annotation → GO/KEGG

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(harmony)
  library(SingleR)
  library(celldex)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(data.table)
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
code_dir <- file.path(out_dir, "code")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

cat(paste0(rep("=", 60), collapse = ""), "\n")
cat("Block01: scRNA-seq Processing & Cell Annotation\n")
cat(paste0(rep("=", 60), collapse = ""), "\n")

jackstraw_replicates <- as.integer(Sys.getenv("BLOCK01_JACKSTRAW_REPLICATES", "20"))
if (is.na(jackstraw_replicates) || jackstraw_replicates < 1) jackstraw_replicates <- 20
presto_available <- requireNamespace("presto", quietly = TRUE)
cat(sprintf("presto_available_for_wilcox\t%s\n", presto_available))

# ---- 1. Load data ----
cat("\n[1] Loading GSE149614 scRNA-seq data...\n")
count_file <- "data/single_cell_gse149614/GSE149614_HCC.scRNAseq.S71915.count.txt.gz"
meta_file <- "data/single_cell_gse149614/GSE149614_HCC.metadata.updated.txt"
cache_dir <- file.path(out_dir, "cache")
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
mtx_file <- file.path(cache_dir, "GSE149614_counts_genes_by_cells.mtx")
genes_file <- file.path(cache_dir, "GSE149614_genes.tsv")
cells_file <- file.path(cache_dir, "GSE149614_cells.tsv")

# Read metadata
metadata <- read.table(meta_file, header = TRUE, sep = "\t", row.names = 1, stringsAsFactors = FALSE)
cat(sprintf("    Metadata: %d cells\n", nrow(metadata)))

build_sparse_cache <- function(count_file, mtx_file, genes_file, cells_file) {
  cat("    Building sparse MatrixMarket cache from GEO count table...\n")
  py_candidates <- c(
    Sys.getenv("LIHC_PYTHON", ""),
    file.path(proj_dir, "graphban_env", "bin", "python"),
    Sys.which("python3"),
    Sys.which("python")
  )
  py <- ""
  for (candidate in py_candidates[nzchar(py_candidates)]) {
    status <- suppressWarnings(system2(candidate, c("-c", shQuote("import numpy, scipy")), stdout = FALSE, stderr = FALSE))
    if (identical(status, 0L)) {
      py <- candidate
      break
    }
  }
  if (!nzchar(py)) {
    stop("A Python with numpy and scipy is required to stream the gzipped count table into sparse MatrixMarket format.")
  }
  cat(sprintf("    Sparse cache helper Python: %s\n", py))
  helper <- tempfile(fileext = ".py")
  writeLines(c(
    "import gzip",
    "import numpy as np",
    "from scipy import sparse, io",
    "from pathlib import Path",
    "count_file, mtx_file, genes_file, cells_file = map(Path, __import__('sys').argv[1:])",
    "with gzip.open(count_file, 'rt') as handle:",
    "    cells = handle.readline().rstrip('\\n').split('\\t')",
    "    genes, data, rows, cols = [], [], [], []",
    "    for gene_idx, line in enumerate(handle):",
    "        parts = line.rstrip('\\n').split('\\t')",
    "        genes.append(parts[0])",
    "        values = np.fromstring('\\t'.join(parts[1:]), sep='\\t', dtype=np.float32)",
    "        nz = np.flatnonzero(values)",
    "        if nz.size:",
    "            rows.extend([gene_idx] * int(nz.size))",
    "            cols.extend(nz.astype(np.int32).tolist())",
    "            data.extend(values[nz].tolist())",
    "        if (gene_idx + 1) % 5000 == 0:",
    "            print(f'      streamed {gene_idx + 1} genes', flush=True)",
    "matrix = sparse.coo_matrix((np.asarray(data, dtype=np.float32), (np.asarray(rows, dtype=np.int32), np.asarray(cols, dtype=np.int32))), shape=(len(genes), len(cells))).tocsr()",
    "io.mmwrite(str(mtx_file), matrix)",
    "genes_file.write_text('\\n'.join(genes) + '\\n')",
    "cells_file.write_text('\\n'.join(cells) + '\\n')",
    "print(f'      sparse cache: {matrix.shape[0]} genes x {matrix.shape[1]} cells, nnz={matrix.nnz}', flush=True)"
  ), helper)
  status <- system2(py, c(helper, count_file, mtx_file, genes_file, cells_file))
  unlink(helper)
  if (!identical(status, 0L)) stop("Failed to build sparse count cache.")
}

if (!file.exists(mtx_file) || !file.exists(genes_file) || !file.exists(cells_file)) {
  build_sparse_cache(count_file, mtx_file, genes_file, cells_file)
} else {
  cat("    Using existing sparse MatrixMarket cache.\n")
}

gene_names <- readLines(genes_file)
cell_barcodes <- readLines(cells_file)
counts_sparse <- readMM(mtx_file)
counts_sparse <- as(counts_sparse, "dgCMatrix")
rownames(counts_sparse) <- gene_names
colnames(counts_sparse) <- cell_barcodes

cat(sprintf("    Raw matrix: %d genes x %d cells\n", nrow(counts_sparse), ncol(counts_sparse)))
cat(sprintf("    Sample cell barcodes (count): %s\n", paste(head(colnames(counts_sparse), 3), collapse=", ")))
cat(sprintf("    Sample cell barcodes (meta): %s\n", paste(head(rownames(metadata), 3), collapse=", ")))

common_cells <- intersect(colnames(counts_sparse), rownames(metadata))
cat(sprintf("    Common cells: %d (of %d count, %d meta)\n",
            length(common_cells), ncol(counts_sparse), nrow(metadata)))
if (length(common_cells) == 0) stop("No matched cells between count matrix and metadata.")
counts_sparse <- counts_sparse[, common_cells, drop = FALSE]
metadata <- metadata[common_cells, , drop = FALSE]

# Create Seurat object (genes x cells, Seurat expects gene rows x cell cols)
cat(sprintf("    Creating Seurat object: %d genes x %d cells\n",
            nrow(counts_sparse), ncol(counts_sparse)))
so <- CreateSeuratObject(counts = counts_sparse, meta.data = metadata[colnames(counts_sparse), ],
                         project = "HCC_scRNA")

# ---- 2. QC Filtering (per spec) ----
cat("\n[2] QC Filtering...\n")
# Calculate QC metrics
so[["percent.mt"]] <- PercentageFeatureSet(so, pattern = "^MT-")
hb_genes <- grep("^HB[ABDEGMQZ]", rownames(so), value = TRUE)
if (length(hb_genes) > 0) {
  so[["percent.hb"]] <- PercentageFeatureSet(so, features = hb_genes)
} else {
  so[["percent.hb"]] <- 0
}

cat(sprintf("    Before filter: %d cells\n", ncol(so)))
qc_before <- so@meta.data
qc_before$cell_id <- rownames(qc_before)
write.table(qc_before, file.path(data_dir, "block01_qc_metrics_before_filter.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# Per spec: nFeature > 200, 101 < nFeature < 6000, MT% < 20%, hemoglobin gene% < 5%
so <- subset(so,
  nFeature_RNA > 200 &
  nFeature_RNA > 101 & nFeature_RNA < 6000 &
  percent.mt < 20 &
  percent.hb < 5
)
cat(sprintf("    After filter: %d cells, %d genes\n", ncol(so), nrow(so)))

# Filter genes: expressed in >= 3 cells
gene_counts <- rowSums(GetAssayData(so, layer = "counts") > 0)
so <- so[gene_counts >= 3, ]
cat(sprintf("    After gene filter: %d genes\n", nrow(so)))
qc_after <- so@meta.data
qc_after$cell_id <- rownames(qc_after)
write.table(qc_after, file.path(data_dir, "block01_qc_metrics_after_filter.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# QC violin plots summarized by tissue site, so the master panel remains readable.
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
save_plot_pair(p_qc, "Block01_panel_A_QC_violin", width = 16, height = 6)

# ---- 3. Normalize & HVG ----
cat("\n[3] Normalization & HVG selection...\n")
so <- NormalizeData(so, normalization.method = "LogNormalize", scale.factor = 10000)
so <- FindVariableFeatures(so, selection.method = "vst", nfeatures = 2000)
cat(sprintf("    Top10 HVGs: %s\n", paste(head(VariableFeatures(so), 10), collapse = ", ")))

# HVG plot
top10_hvg <- head(VariableFeatures(so), 10)
p_hvg_base <- VariableFeaturePlot(so)
p_hvg <- LabelPoints(plot = p_hvg_base, points = top10_hvg, repel = TRUE) +
  ggtitle("Top 2000 Variable Genes (GSE149614)")
save_plot_pair(p_hvg, "Block01_panel_B_HVG_top2000", width = 10, height = 6)
hvg_info <- HVFInfo(so)
hvg_info$gene <- rownames(hvg_info)
hvg_info$highly_variable <- rownames(hvg_info) %in% VariableFeatures(so)
write.table(hvg_info, file.path(data_dir, "block01_highly_variable_genes.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# ---- 4. Scale & PCA ----
cat("\n[4] Scaling & PCA...\n")
so <- ScaleData(so, features = VariableFeatures(so))
so <- RunPCA(so, features = VariableFeatures(so), npcs = 50)

# JackStraw for PC significance (per spec)
cat("    Running JackStraw (may take a while)...\n")
so <- JackStraw(so, num.replicate = jackstraw_replicates, dims = 40)
so <- ScoreJackStraw(so, dims = 1:40)

# Determine significant PCs (P < 0.05)
jackstraw_pvals <- JS(so[["pca"]], slot = "overall.p.values")
sig_pcs <- which(jackstraw_pvals[, 2] < 0.05)
n_sig_pcs <- length(sig_pcs)
cat(sprintf("    Significant PCs (P<0.05): %d (PCs %s)\n", n_sig_pcs,
            paste(range(sig_pcs), collapse = "-")))

# Elbow plot
p_elbow <- ElbowPlot(so, ndims = 50) + ggtitle("PCA Elbow Plot")
save_plot_pair(p_elbow, "Block01_panel_C_PCA_elbow", width = 8, height = 5)
pca_sd <- so[["pca"]]@stdev
pca_var <- pca_sd^2 / sum(pca_sd^2)
pca_df <- data.frame(
  PC = seq_along(pca_var),
  stdev = pca_sd,
  variance_ratio = pca_var,
  cumulative_variance = cumsum(pca_var)
)
write.table(pca_df, file.path(data_dir, "block01_pca_variance.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
jackstraw_df <- data.frame(
  PC = jackstraw_pvals[, 1],
  p_value = jackstraw_pvals[, 2],
  significant_p_lt_0_05 = jackstraw_pvals[, 2] < 0.05
)
write.table(jackstraw_df, file.path(data_dir, "block01_jackstraw_pc_significance.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# JackStraw plot
p_js <- JackStrawPlot(so, dims = 1:40)
save_plot_pair(p_js, "Block01_supplement_JackStraw", width = 10, height = 6)

# Use significant PCs for downstream (minimum 10)
ndim <- max(10, n_sig_pcs)
cat(sprintf("    Using %d PCs for clustering\n", ndim))

# ---- 5. Harmony batch correction (per spec) ----
cat("\n[5] Harmony batch correction...\n")
so <- RunHarmony(so, group.by.vars = "sample", reduction.use = "pca",
                 dims.use = 1:ndim, theta = 2)
cat("    Harmony complete\n")

# ---- 6. Clustering (per spec: resolution=0.2) ----
cat("\n[6] Clustering (resolution=0.2)...\n")
so <- RunUMAP(so, reduction = "harmony", dims = 1:ndim)
so <- FindNeighbors(so, reduction = "harmony", dims = 1:ndim)
so <- FindClusters(so, resolution = 0.2)

n_clusters <- length(unique(so$seurat_clusters))
cat(sprintf("    Clusters: %d\n", n_clusters))

# UMAP by cluster
p_umap_cluster <- DimPlot(so, reduction = "umap", group.by = "seurat_clusters",
                          label = TRUE, repel = TRUE) +
  ggtitle(sprintf("UMAP — %d Clusters (res=0.2)", n_clusters))
save_plot_pair(p_umap_cluster, "Block01_panel_E_UMAP_clusters_resolution_0.2", width = 10, height = 8)

# UMAP by sample
p_umap_sample <- DimPlot(so, reduction = "umap", group.by = "sample") +
  ggtitle("UMAP — by Sample")
save_plot_pair(p_umap_sample, "Block01_panel_D_UMAP_sample", width = 12, height = 8)

# UMAP by site (Tumor/Normal)
p_umap_site <- DimPlot(so, reduction = "umap", group.by = "site") +
  ggtitle("UMAP — by Site (Tumor/Normal/PVTT/Lymph)")

# ---- 7. FindAllMarkers (per spec) ----
cat("\n[7] Finding marker genes (per spec: logfc=0.25, min.pct=0.1, only.pos=TRUE)...\n")
all_markers <- FindAllMarkers(so, only.pos = TRUE, logfc.threshold = 0.25,
                               min.pct = 0.1, test.use = "wilcox")
cat(sprintf("    Found %d marker genes across clusters\n", nrow(all_markers)))

# Save markers
write.table(all_markers, file.path(data_dir, "block01_cluster_markers.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# Top markers heatmap
top5_markers <- all_markers %>% group_by(cluster) %>% top_n(5, wt = avg_log2FC)
p_heatmap <- DoHeatmap(so, features = unique(top5_markers$gene), size = 3) +
  ggtitle("Top 5 Marker Genes per Cluster")

# ---- 8. Cell type annotation with SingleR ----
cat("\n[8] Cell type annotation (SingleR + celldex)...\n")
if ("celltype" %in% colnames(so@meta.data)) {
  so$celltype_geo <- so$celltype
} else {
  so$celltype_geo <- NA_character_
}

singler_status <- "not_run"
cluster_anno <- setNames(rep(NA_character_, length(levels(so$seurat_clusters))), levels(so$seurat_clusters))
try({
  ref <- HumanPrimaryCellAtlasData()
  cat(sprintf("    Reference: %d cell types\n", length(unique(ref$label.main))))

  pred <- SingleR(test = GetAssayData(so, layer = "data"),
                  ref = ref,
                  labels = ref$label.main,
                  clusters = so$seurat_clusters)
  cat(sprintf("    SingleR annotations:\n"))
  for (i in seq_len(nrow(pred))) {
    cat(sprintf("      Cluster %s -> %s\n", rownames(pred)[i], pred$labels[i]))
  }

  cluster_anno <- setNames(pred$labels, rownames(pred))
  singler_status <- "completed"
}, silent = TRUE)
if (!identical(singler_status, "completed")) {
  singler_status <- "failed_missing_or_incompatible_dependency"
  cat("    SingleR did not complete; final labels will use GEO curated labels plus CellMarker evidence.\n")
}
so$celltype_singler <- unname(cluster_anno[as.character(so$seurat_clusters)])

# CellMarker/HCC literature-style canonical markers used to support final lineage labels.
cellmarker_sets <- list(
  `T/NK` = c("CD3D", "CD3E", "TRAC", "NKG7", "GNLY", "KLRD1"),
  B = c("MS4A1", "CD79A", "CD79B", "MZB1", "JCHAIN"),
  Myeloid = c("LYZ", "LST1", "S100A8", "S100A9", "FCGR3A", "C1QA"),
  Fibroblast = c("COL1A1", "COL1A2", "DCN", "LUM", "ACTA2"),
  Endothelial = c("PECAM1", "VWF", "KDR", "ENG", "CLDN5"),
  Hepatocyte = c("ALB", "APOA1", "APOB", "TTR", "KRT18", "EPCAM")
)
write.table(
  do.call(rbind, lapply(names(cellmarker_sets), function(ct) {
    data.frame(celltype = ct, marker_gene = cellmarker_sets[[ct]], stringsAsFactors = FALSE)
  })),
  file.path(data_dir, "block01_cellmarker_reference_genes.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

expr_data <- GetAssayData(so, assay = "RNA", layer = "data")
cluster_ids <- levels(so$seurat_clusters)
canonical_rows <- list()
for (cluster_id in cluster_ids) {
  cells <- colnames(so)[as.character(so$seurat_clusters) == cluster_id]
  for (ct in names(cellmarker_sets)) {
    genes <- intersect(cellmarker_sets[[ct]], rownames(expr_data))
    score <- if (length(genes) == 0 || length(cells) == 0) NA_real_ else mean(Matrix::colMeans(expr_data[genes, cells, drop = FALSE]))
    canonical_rows[[length(canonical_rows) + 1]] <- data.frame(
      cluster = cluster_id,
      candidate_celltype = ct,
      canonical_marker_score = score,
      stringsAsFactors = FALSE
    )
  }
}
canonical_scores <- do.call(rbind, canonical_rows)
canonical_best <- canonical_scores %>%
  group_by(cluster) %>%
  arrange(desc(canonical_marker_score), .by_group = TRUE) %>%
  slice(1) %>%
  ungroup()

geo_majority <- so@meta.data %>%
  mutate(cluster = as.character(seurat_clusters), celltype_geo = as.character(celltype_geo)) %>%
  filter(!is.na(celltype_geo), celltype_geo != "") %>%
  count(cluster, celltype_geo, name = "n_cells") %>%
  group_by(cluster) %>%
  arrange(desc(n_cells), .by_group = TRUE) %>%
  slice(1) %>%
  ungroup()

annotation_table <- data.frame(
  cluster = cluster_ids,
  singler_label = as.character(cluster_anno[cluster_ids]),
  stringsAsFactors = FALSE
) %>%
  left_join(canonical_best, by = "cluster") %>%
  left_join(geo_majority, by = "cluster") %>%
  mutate(
    final_celltype = ifelse(!is.na(celltype_geo) & celltype_geo != "", celltype_geo, candidate_celltype),
    annotation_source = case_when(
      singler_status == "completed" & !is.na(celltype_geo) & celltype_geo != "" ~ "GEO_curated_label_with_SingleR_and_CellMarker_marker_evidence",
      singler_status == "completed" ~ "SingleR_label_with_CellMarker_marker_evidence",
      !is.na(celltype_geo) & celltype_geo != "" ~ "GEO_curated_label_with_CellMarker_marker_evidence; SingleR_not_used_for_final_label",
      TRUE ~ "CellMarker_marker_evidence; SingleR_not_used_for_final_label"
    )
  )
write.table(annotation_table, file.path(data_dir, "block01_cluster_annotation_evidence.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cluster_to_final <- setNames(annotation_table$final_celltype, annotation_table$cluster)
so$celltype <- unname(cluster_to_final[as.character(so$seurat_clusters)])
cat(sprintf("    Final cell types: %s\n", paste(unique(so$celltype), collapse = ", ")))

# UMAP by celltype
p_umap_ct <- DimPlot(so, reduction = "umap", group.by = "celltype", label = TRUE, repel = TRUE) +
  ggtitle("UMAP — Cell Types")
save_plot_pair(p_umap_ct, "Block01_panel_F_UMAP_celltype", width = 12, height = 8)

# ---- 9. Cell proportion visualization ----
cat("\n[9] Cell proportion by sample and site...\n")
composition_outputs <- build_composition_outputs(so)
cell_props_df <- composition_outputs$sample
write.table(cell_props_df, file.path(data_dir, "block01_celltype_sample_composition.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
site_props_df <- composition_outputs$site
write.table(site_props_df, file.path(data_dir, "block01_site_celltype_composition.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(composition_outputs$site_stats, file.path(data_dir, "block01_celltype_composition_site_kruskal.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(composition_outputs$pairwise_stats, file.path(data_dir, "block01_celltype_composition_site_pairwise_wilcoxon.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

p_sample_props <- ggplot(cell_props_df, aes(x = Sample, y = Proportion, fill = CellType)) +
  geom_bar(stat = "identity", position = "fill") +
  facet_grid(. ~ Site, scales = "free_x", space = "free_x") +
  theme_minimal() +
  labs(x = "Sample", y = "Proportion", title = "Cell Type Proportions by Sample") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        panel.spacing.x = unit(0.4, "lines"))
save_plot_pair(p_sample_props, "Block01_panel_H_cell_proportions_by_sample", width = 14, height = 6)

p_site_props <- ggplot(site_props_df, aes(x = Site, y = Proportion, fill = CellType)) +
  geom_bar(stat = "identity", position = "fill", width = 0.75) +
  theme_minimal(base_size = 10) +
  labs(x = NULL, y = "Proportion", title = "Cell-type composition by site") +
  theme(legend.position = "right")
save_plot_pair(p_site_props, "Block01_supplement_cell_proportions_by_site", width = 9, height = 6)

# Marker gene expression dotplot using the full RNA log-normalized matrix, not scaled HVG values.
marker_panel_features <- unique(unlist(cellmarker_sets, use.names = FALSE))
marker_panel_features <- marker_panel_features[marker_panel_features %in% rownames(so)]
marker_dot <- build_log_normalized_marker_dotplot(so, marker_panel_features, group_col = "celltype")
p_dot <- marker_dot$plot
write.table(marker_dot$data, file.path(data_dir, "block01_marker_dotplot_log_normalized_expression.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
save_plot_pair(p_dot, "Block01_panel_G_marker_dotplot_log_normalized_RNA", width = 14, height = 6)

cat("    Finding cell-type marker genes for final annotated lineages...\n")
celltype_markers <- FindAllMarkers(
  so,
  group.by = "celltype",
  only.pos = TRUE,
  logfc.threshold = 0.25,
  min.pct = 0.1,
  test.use = "wilcox"
)
write.table(celltype_markers, file.path(data_dir, "block01_celltype_markers.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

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

# ---- 10. GO/KEGG per cell type ----
cat("\n[10] GO/KEGG enrichment per cell type...\n")

go_results <- list()
kegg_results <- list()
for (ct in unique(so$celltype)) {
  clusters_for_ct <- names(cluster_to_final)[cluster_to_final == ct]
  ct_markers <- all_markers[as.character(all_markers$cluster) %in% clusters_for_ct, "gene"]
  if (length(ct_markers) < 5) next

  entrez_ids <- bitr(ct_markers, fromType = "SYMBOL", toType = "ENTREZID",
                     OrgDb = org.Hs.eg.db)

  if (nrow(entrez_ids) < 5) next

  go_bp <- enrichGO(gene = entrez_ids$ENTREZID, OrgDb = org.Hs.eg.db,
                    ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05,
                    qvalueCutoff = 0.2)

  if (!is.null(go_bp) && nrow(go_bp) > 0) {
    go_results[[ct]] <- go_bp
    write.table(as.data.frame(go_bp),
                file.path(data_dir, paste0("block01_GO_BP_", gsub("/", "_", ct), ".tsv")),
                sep = "\t", row.names = FALSE, quote = FALSE)
    cat(sprintf("    %s: %d GO BP terms (%s)\n", ct, nrow(go_bp),
                paste(head(go_bp$Description, 2), collapse = "; ")))
  } else {
    cat(sprintf("    %s: no GO terms\n", ct))
  }

  kegg <- enrichKEGG(gene = entrez_ids$ENTREZID, organism = "hsa",
                     pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 0.2)
  if (!is.null(kegg) && nrow(kegg) > 0) {
    kegg_results[[ct]] <- kegg
    write.table(as.data.frame(kegg),
                file.path(data_dir, paste0("block01_KEGG_", gsub("/", "_", ct), ".tsv")),
                sep = "\t", row.names = FALSE, quote = FALSE)
    cat(sprintf("    %s: %d KEGG terms (%s)\n", ct, nrow(kegg),
                paste(head(kegg$Description, 2), collapse = "; ")))
  } else {
    cat(sprintf("    %s: no KEGG terms\n", ct))
  }
}

# ---- 11. Save Seurat object & outputs ----
cat("\n[11] Saving results...\n")
saveRDS(so, file.path(data_dir, "block01_seurat_object.rds"))

# Save UMAP coordinates
umap_df <- Embeddings(so, "umap")
colnames(umap_df) <- c("UMAP_1", "UMAP_2")
meta_out <- so@meta.data[, c("sample", "site", "patient", "celltype", "seurat_clusters")]
meta_out$cell_id <- rownames(meta_out)
out_df <- cbind(meta_out, umap_df[rownames(meta_out), ])
write.table(out_df, file.path(data_dir, "block01_umap_coordinates.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# Summary
sink(file.path(out_dir, "summary.txt"))
cat("block\t01_scrna_processing_annotation\n")
cat("data\tGSE149614 (10 HCC + 8 adjacent normal)\n")
cat("n_cells\t", ncol(so), "\n")
cat("n_genes\t", nrow(so), "\n")
cat("filtering\tnFeature>200, 101<nFeature<6000, MT%<20%, hemoglobin gene%<5%, genes in >=3 cells\n")
cat("normalization\tLogNormalize (10K)\n")
cat("n_hvg\t2000\n")
cat("jackstraw_replicates\t", jackstraw_replicates, "\n")
cat("batch_correction\tHarmony (by sample)\n")
cat("clustering_resolution\t0.2\n")
cat("n_clusters\t", n_clusters, "\n")
cat("ndim_used\t", ndim, "\n")
cat("cell_types\t", paste(unique(so$celltype), collapse = ", "), "\n")
cat("annotation_method\tFinal labels use GEO-provided metadata cell types, supported by cluster FindAllMarkers and CellMarker/canonical marker evidence; SingleR is recorded separately and is not claimed as the final source unless completed\n")
cat("singler_status\t", singler_status, "\n")
cat("marker_thresholds\tlogfc=0.25, min.pct=0.1, only.pos=TRUE\n")
cat("presto_available_for_wilcox\t", presto_available, "\n")
cat("cellmarker_reference\tblock01_cellmarker_reference_genes.tsv\n")
cat("annotation_evidence\tblock01_cluster_annotation_evidence.tsv\n")
cat("marker_dotplot_expression\tRNA assay log-normalized data layer; full marker set, not scaled HVG matrix\n")
cat("composition\tSample-level cell-type proportions plus Tumor/Normal/PVTT/Lymph site comparison statistics\n")
cat("enrichment\tGO BP and KEGG per final cell type when enough marker genes map to ENTREZ IDs\n")
cat("master_panel\tfigures/Block01_scRNA_processing_annotation_master_figure.png\n")
cat("individual_panels\tfigures/Block01_panel_A_QC_violin.png; figures/Block01_panel_B_HVG_top2000.png; figures/Block01_panel_C_PCA_elbow.png; figures/Block01_panel_D_UMAP_sample.png; figures/Block01_panel_E_UMAP_clusters_resolution_0.2.png; figures/Block01_panel_F_UMAP_celltype.png; figures/Block01_panel_G_marker_dotplot_log_normalized_RNA.png; figures/Block01_panel_H_cell_proportions_by_sample.png\n")
cat("supplement_figures\tfigures/Block01_supplement_JackStraw.png; figures/Block01_supplement_cell_proportions_by_site.png\n")
sink()

cat("\n=== Block01 Complete ===\n")
