#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(Matrix)
  library(ggplot2)
})

find_project_root <- function() {
  starts <- c(Sys.getenv("LIHC_PROJECT_ROOT", ""), getwd())
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    starts <- c(sub("^--file=", "", file_arg[[1]]), starts)
  }
  for (start in starts[nzchar(starts)]) {
    cur <- normalizePath(if (dir.exists(start)) start else dirname(start), mustWork = TRUE)
    repeat {
      if (dir.exists(file.path(cur, "analysis")) && dir.exists(file.path(cur, "data"))) return(cur)
      parent <- dirname(cur)
      if (identical(parent, cur)) break
      cur <- parent
    }
  }
  stop("Cannot locate project root.", call. = FALSE)
}

root <- find_project_root()
block_dir <- file.path(root, "results", "block10_sc_spatial_joint_analysis")
data_dir <- file.path(block_dir, "data")
results_dir <- file.path(block_dir, "results")
figures_dir <- file.path(block_dir, "figures")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

seurat_path <- file.path(root, "results", "block01_scrna_processing_annotation", "data", "block01_seurat_object.rds")
state_cells_path <- file.path(root, "results", "block04_key_cell_state_partition", "data", "block04_key_cell_scores_with_states.tsv.gz")
hvg_path <- file.path(root, "results", "block01_scrna_processing_annotation", "data", "block01_highly_variable_genes.tsv")
celltype_marker_path <- file.path(root, "results", "block01_scrna_processing_annotation", "data", "block01_celltype_markers.tsv")
state_marker_path <- file.path(root, "results", "block04_key_cell_state_partition", "data", "block04_state_findallmarkers.tsv")
hms_deg_path <- file.path(root, "results", "block04_key_cell_state_partition", "data", "block04_hms_upregulated_deg_top200.tsv")
block08_marker_path <- file.path(root, "results", "block08_key_cell_subtype_survival", "data", "block08_state_marker_top30.tsv")

required_inputs <- c(seurat_path, state_cells_path, hvg_path, celltype_marker_path, state_marker_path)
missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs) > 0) {
  stop("Missing Block10 reference input(s):\n", paste(missing_inputs, collapse = "\n"), call. = FALSE)
}

class_order <- c(
  "Hepatocyte",
  "Endothelial",
  "Myeloid",
  "T/NK",
  "B",
  "Fibroblast_LMS",
  "Fibroblast_MMS",
  "Fibroblast_HMS"
)

message("Block10 reference prep: loading current Block01 Seurat object")
seu <- readRDS(seurat_path)
DefaultAssay(seu) <- "RNA"
metadata <- as.data.table(seu@meta.data, keep.rownames = "Cell")
if (!"celltype" %in% names(metadata)) {
  stop("Block01 Seurat metadata lacks `celltype`.", call. = FALSE)
}

message("Block10 reference prep: adding current Block04 fibroblast mechanical states")
state_cells <- fread(state_cells_path, select = c("Cell", "MechanicalState"))
metadata <- merge(metadata, state_cells, by = "Cell", all.x = TRUE, sort = FALSE)
metadata[, reference_class := celltype]
metadata[celltype == "Fibroblast" & !is.na(MechanicalState), reference_class := paste0("Fibroblast_", MechanicalState)]
metadata <- metadata[reference_class %in% class_order]
metadata[, reference_class := factor(reference_class, levels = class_order)]

class_counts <- data.table(reference_class = class_order)
class_counts[, n_cells := vapply(class_order, function(cls) sum(metadata$reference_class == cls), integer(1))]
if (any(class_counts$n_cells == 0)) {
  stop("Reference class has zero cells: ", paste(class_counts[n_cells == 0, reference_class], collapse = ", "), call. = FALSE)
}

message("Block10 reference prep: selecting informative genes from Block01/04/08 outputs")
hvg <- fread(hvg_path)
if ("highly_variable" %in% names(hvg)) {
  hvg <- hvg[highly_variable == TRUE]
}
if ("variance.standardized" %in% names(hvg)) {
  setorder(hvg, -variance.standardized)
}
hvg_genes <- hvg$gene

celltype_markers <- fread(celltype_marker_path)
state_markers <- fread(state_marker_path)
marker_genes <- unique(c(
  celltype_markers[avg_log2FC > 0][order(cluster, p_val_adj, -avg_log2FC), head(.SD, 250), by = cluster]$gene,
  state_markers[avg_log2FC > 0][order(cluster, p_val_adj, -avg_log2FC), head(.SD, 250), by = cluster]$gene
))
if (file.exists(hms_deg_path)) {
  marker_genes <- unique(c(marker_genes, fread(hms_deg_path)$gene))
}
if (file.exists(block08_marker_path)) {
  marker_genes <- unique(c(marker_genes, fread(block08_marker_path)$gene))
}

max_genes <- as.integer(Sys.getenv("BLOCK10_REFERENCE_MAX_GENES", "3000"))
if (is.na(max_genes) || max_genes < 500) {
  stop("BLOCK10_REFERENCE_MAX_GENES must be >= 500.", call. = FALSE)
}

message("Block10 reference prep: extracting raw counts")
counts <- tryCatch(
  GetAssayData(seu, assay = "RNA", layer = "counts"),
  error = function(e) GetAssayData(seu, assay = "RNA", slot = "counts")
)
if (!inherits(counts, "dgCMatrix")) counts <- as(counts, "dgCMatrix")

cells <- intersect(colnames(counts), metadata$Cell)
metadata <- metadata[match(cells, Cell)]
if (!identical(metadata$Cell, cells)) {
  stop("Cell metadata alignment failed.", call. = FALSE)
}

priority_genes <- unique(c(marker_genes, hvg_genes))
gene_keep <- intersect(priority_genes, rownames(counts))
if (length(gene_keep) > max_genes) {
  gene_keep <- gene_keep[seq_len(max_genes)]
}
if (length(gene_keep) < max_genes) {
  expressed <- Matrix::rowSums(counts)
  expressed <- sort(expressed, decreasing = TRUE)
  add_genes <- setdiff(names(expressed), gene_keep)
  gene_keep <- unique(c(gene_keep, head(add_genes, max_genes - length(gene_keep))))
}
if (length(gene_keep) < 500) {
  stop("Too few genes available for Block10 reference signatures: ", length(gene_keep), call. = FALSE)
}

counts <- counts[gene_keep, cells, drop = FALSE]
groups <- as.character(metadata$reference_class)

message("Block10 reference prep: computing class mean raw-count signatures")
mean_matrix <- matrix(0, nrow = nrow(counts), ncol = length(class_order), dimnames = list(rownames(counts), class_order))
for (cls in class_order) {
  idx <- which(groups == cls)
  mean_matrix[, cls] <- Matrix::rowMeans(counts[, idx, drop = FALSE])
}
mean_counts <- data.table(gene = rownames(mean_matrix), as.data.table(mean_matrix))

profile_matrix <- as.matrix(mean_counts[, ..class_order])
lib_sizes <- colSums(profile_matrix)
logcpm_matrix <- log1p(t(t(profile_matrix) / pmax(lib_sizes, 1)) * 1e6)
logcpm <- data.table(gene = mean_counts$gene, as.data.table(logcpm_matrix))

metadata_out <- metadata[, .(Cell, sample, site, patient, stage, virus, celltype, MechanicalState, reference_class)]
site_comp <- metadata_out[, .N, by = .(site, reference_class)]
site_comp[, fraction := N / sum(N), by = site]

fwrite(mean_counts, file.path(data_dir, "block10_reference_mean_counts.tsv"), sep = "\t")
fwrite(logcpm, file.path(data_dir, "block10_reference_logcpm_profiles.tsv"), sep = "\t")
fwrite(class_counts, file.path(data_dir, "block10_reference_class_counts.tsv"), sep = "\t")
fwrite(metadata_out, file.path(data_dir, "block10_reference_cell_assignments.tsv"), sep = "\t")
fwrite(site_comp, file.path(data_dir, "block10_reference_site_composition.tsv"), sep = "\t")
fwrite(data.table(gene = gene_keep), file.path(data_dir, "block10_reference_selected_genes.tsv"), sep = "\t")

p_counts <- ggplot(class_counts, aes(x = reference_class, y = n_cells, fill = reference_class)) +
  geom_col(width = 0.72) +
  geom_text(aes(label = n_cells), vjust = -0.25, size = 3.2) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    legend.position = "none",
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  ) +
  labs(
    title = "Block10 scRNA reference classes for cell2location",
    subtitle = "Current Block01 cell types and Block04 fibroblast LMS/MMS/HMS states",
    x = NULL,
    y = "QC cells"
  )
ggsave(file.path(figures_dir, "Block10_reference_class_counts.png"), p_counts, width = 9, height = 5, dpi = 260, bg = "white")
ggsave(file.path(figures_dir, "Block10_reference_class_counts.pdf"), p_counts, width = 9, height = 5, bg = "white")

summary <- data.table(
  item = c("reference_cells", "reference_classes", "selected_genes", "max_genes", "source"),
  value = c(nrow(metadata_out), length(class_order), length(gene_keep), max_genes, "Block01_current_Seurat_plus_Block04_current_states")
)
fwrite(summary, file.path(results_dir, "block10_reference_prep_summary.tsv"), sep = "\t")

message("Block10 reference prep completed: ", data_dir)
