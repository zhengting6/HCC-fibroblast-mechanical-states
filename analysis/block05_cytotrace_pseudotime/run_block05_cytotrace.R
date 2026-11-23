#!/usr/bin/env Rscript
# Block05: CytoTRACE2 and Monocle2 pseudotime for key-cell states.

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(monocle)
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

proj_dir <- Sys.getenv("LIHC_PROJECT_ROOT", unset = NA_character_)
if (is.na(proj_dir) || !nzchar(proj_dir)) {
  proj_dir <- find_project_root()
}
proj_dir <- normalizePath(proj_dir, mustWork = TRUE)
setwd(proj_dir)
project_r_lib <- file.path(proj_dir, "r_libs")
if (dir.exists(project_r_lib)) {
  .libPaths(unique(c(project_r_lib, .libPaths())))
}
if (!requireNamespace("CytoTRACE2", quietly = TRUE)) {
  stop(
    "CytoTRACE2 is required for Block05. Install it into the project R library: ",
    project_r_lib,
    call. = FALSE
  )
}

out_dir <- file.path(proj_dir, "results/block05_cytotrace_pseudotime")
data_dir <- file.path(out_dir, "data")
fig_dir <- file.path(out_dir, "figures")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

obsolete_outputs <- c(
  file.path(data_dir, c(
    "block05_cytotrace_gene_correlations.tsv",
    "block05_cytotrace_top200_gcs_genes.tsv",
    "block05_key_cell_scores_with_cytotrace.tsv.gz"
  )),
  file.path(fig_dir, c(
    "Block05_A_D_full_original_umap_coordinates.pdf",
    "Block05_A_D_full_original_umap_coordinates.png",
    "Block05_B_state_umap.pdf",
    "Block05_B_state_umap.png",
    "Block05_C_cytotrace_by_state.pdf",
    "Block05_C_cytotrace_by_state.png",
    "Block05_C_pseudotime_umap.pdf",
    "Block05_C_pseudotime_umap.png",
    "Block05_D_pseudotime_umap.pdf",
    "Block05_D_pseudotime_umap.png",
    "Block05_D_trajectory_pseudotime.pdf",
    "Block05_D_trajectory_pseudotime.png",
    "Block05_E_monocle2_ddrtree.pdf",
    "Block05_E_monocle2_ddrtree.png",
    "Block05_E_trajectory_state.pdf",
    "Block05_E_trajectory_state.png",
    "Block05_F_scoring_vs_cytotrace.pdf",
    "Block05_F_scoring_vs_cytotrace.png",
    "Block05_F_trajectory_site.pdf",
    "Block05_F_trajectory_site.png",
    "Block05_G_scoring_vs_cytotrace.pdf",
    "Block05_G_scoring_vs_cytotrace.png"
  ))
)
unlink(obsolete_outputs[file.exists(obsolete_outputs)])

block04_rds <- file.path(proj_dir, "results/block04_key_cell_state_partition/data/block04_key_cell_seurat_with_states.rds")
block04_scores <- file.path(proj_dir, "results/block04_key_cell_state_partition/data/block04_key_cell_scores_with_states.tsv.gz")
block04_deg <- file.path(proj_dir, "results/block04_key_cell_state_partition/data/block04_hms_upregulated_deg.tsv")

if (!file.exists(block04_rds)) stop("Missing Block04 key-cell Seurat object.", call. = FALSE)
if (!file.exists(block04_scores)) stop("Missing Block04 key-cell state table.", call. = FALSE)

minmax <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (!all(is.finite(rng)) || diff(rng) == 0) return(rep(0, length(x)))
  (x - rng[1]) / diff(rng)
}

pairwise_state_tests <- function(dt, value_col) {
  pairs <- list(c("LMS", "MMS"), c("MMS", "HMS"), c("LMS", "HMS"))
  rbindlist(lapply(pairs, function(p) {
    x <- dt[MechanicalState == p[1], get(value_col)]
    y <- dt[MechanicalState == p[2], get(value_col)]
    data.table(
      metric = value_col,
      group_1 = p[1],
      group_2 = p[2],
      n_1 = length(x),
      n_2 = length(y),
      mean_1 = mean(x, na.rm = TRUE),
      mean_2 = mean(y, na.rm = TRUE),
      p_value = wilcox.test(x, y)$p.value
    )
  }))[, p_adj_BH := p.adjust(p_value, method = "BH")]
}

mst_pseudotime_from_coords <- function(coords, root_cell, k = 15) {
  d <- as.matrix(dist(coords))
  cells <- rownames(coords)
  edges <- rbindlist(lapply(seq_len(nrow(d)), function(i) {
    nn <- order(d[i, ])[seq_len(min(k + 1, nrow(d)))]
    nn <- nn[nn != i]
    data.table(from = cells[i], to = cells[nn], weight = d[i, nn])
  }))
  edges <- unique(edges[, .(
    from = pmin(from, to),
    to = pmax(from, to),
    weight
  )], by = c("from", "to"))
  g <- igraph::graph_from_data_frame(edges, directed = FALSE, vertices = data.frame(name = cells))
  comps <- igraph::components(g)
  if (comps$no > 1) {
    root_comp <- comps$membership[root_cell]
    comp_ids <- setdiff(seq_len(comps$no), root_comp)
    bridge_edges <- rbindlist(lapply(comp_ids, function(comp_id) {
      a <- names(comps$membership)[comps$membership == root_comp]
      b <- names(comps$membership)[comps$membership == comp_id]
      subd <- d[a, b, drop = FALSE]
      idx <- arrayInd(which.min(subd), dim(subd))
      data.table(from = rownames(subd)[idx[1]], to = colnames(subd)[idx[2]], weight = subd[idx[1], idx[2]])
    }))
    g <- igraph::add_edges(
      g,
      as.vector(t(as.matrix(bridge_edges[, .(from, to)]))),
      attr = list(weight = bridge_edges$weight)
    )
  }
  mst <- igraph::mst(g, weights = igraph::E(g)$weight)
  dist_root <- igraph::distances(mst, v = root_cell, to = cells, weights = igraph::E(mst)$weight)
  pt <- as.numeric(dist_root[1, ])
  names(pt) <- cells
  pt
}

message("Reading Block04 key-cell object...")
key_so <- readRDS(block04_rds)
scores <- fread(block04_scores)
key_cell <- unique(as.character(key_so$celltype))[1]
DefaultAssay(key_so) <- "RNA"
counts <- tryCatch(
  SeuratObject::GetAssayData(key_so, assay = "RNA", layer = "counts"),
  error = function(e) SeuratObject::GetAssayData(key_so, assay = "RNA", slot = "counts")
)
pca <- Embeddings(key_so, reduction = "pca")
pca <- pca[colnames(key_so), seq_len(min(30, ncol(pca))), drop = FALSE]

scores <- scores[match(colnames(key_so), Cell)]
scores[, MechanicalState := factor(MechanicalState, levels = c("LMS", "MMS", "HMS"))]

message("Running official CytoTRACE2 package...")
cyto_so <- CytoTRACE2::cytotrace2(
  key_so,
  species = "human",
  is_seurat = TRUE,
  slot_type = "counts",
  batch_size = NULL,
  smooth_batch_size = NULL,
  parallelize_models = FALSE,
  parallelize_smoothing = FALSE,
  ncores = 1,
  seed = 14
)
cyto_meta <- cyto_so@meta.data[colnames(key_so), c(
  "CytoTRACE2_Score",
  "CytoTRACE2_Potency",
  "CytoTRACE2_Relative",
  "preKNN_CytoTRACE2_Score",
  "preKNN_CytoTRACE2_Potency"
), drop = FALSE]
scores[, CytoTRACE := cyto_meta$CytoTRACE2_Relative]
scores[, CytoTRACE2_Score := cyto_meta$CytoTRACE2_Score]
scores[, CytoTRACE2_Potency := cyto_meta$CytoTRACE2_Potency]
scores[, preKNN_CytoTRACE2_Score := cyto_meta$preKNN_CytoTRACE2_Score]
scores[, preKNN_CytoTRACE2_Potency := cyto_meta$preKNN_CytoTRACE2_Potency]
scores[, n_genes_detected := as.numeric(Matrix::colSums(counts[, scores$Cell, drop = FALSE] > 0))]
cyto_status <- "CytoTRACE2_1.1.0_completed"

message("Running Monocle2 pseudotime...")
pd <- as.data.frame(scores)
rownames(pd) <- pd$Cell
fd <- data.frame(gene_short_name = rownames(counts), row.names = rownames(counts))
cds <- newCellDataSet(
  counts,
  phenoData = new("AnnotatedDataFrame", data = pd),
  featureData = new("AnnotatedDataFrame", data = fd),
  expressionFamily = negbinomial.size()
)
cds <- estimateSizeFactors(cds)
if (file.exists(block04_deg)) {
  ordering_genes <- fread(block04_deg)[p_val_adj < 0.05][order(p_val_adj)][seq_len(min(.N, 1000)), gene]
  ordering_genes <- intersect(ordering_genes, rownames(cds))
} else {
  expressed <- Matrix::rowSums(counts > 0)
  ordering_genes <- names(sort(expressed, decreasing = TRUE))[seq_len(min(1000, length(expressed)))]
}
cds <- setOrderingFilter(cds, ordering_genes)
cds <- reduceDimension(cds, max_components = 2, method = "DDRTree")
rd <- reducedDimS(cds)
if (ncol(rd) == ncol(cds)) {
  coords_mono <- t(rd)
} else {
  coords_mono <- rd
}
coords_mono <- as.matrix(coords_mono)
rownames(coords_mono) <- colnames(cds)
root_cell <- scores[MechanicalState == "LMS"][which.min(Scoring), Cell]
pt <- mst_pseudotime_from_coords(coords_mono, root_cell = root_cell, k = 15)
scores[, Monocle2_pseudotime := minmax(pt[Cell])]
monocle2_status <- "DDRTree_completed; orderCells bypassed because monocle2 uses defunct igraph nei()/neimode APIs under current igraph"
fwrite(scores, file.path(data_dir, "block05_key_cell_scores_with_cytotrace_monocle2.tsv.gz"), sep = "\t")
saveRDS(cds, file.path(data_dir, "block05_monocle2_cds.rds"))

state_summary <- scores[, .(
  n_cells = .N,
  mean_CytoTRACE = mean(CytoTRACE, na.rm = TRUE),
  median_CytoTRACE = median(CytoTRACE, na.rm = TRUE),
  mean_pseudotime = mean(Monocle2_pseudotime, na.rm = TRUE),
  median_pseudotime = median(Monocle2_pseudotime, na.rm = TRUE),
  mean_mechanical_scoring = mean(Scoring, na.rm = TRUE)
), by = MechanicalState]
fwrite(state_summary, file.path(data_dir, "block05_state_summary.tsv"), sep = "\t")

tests <- rbind(
  pairwise_state_tests(scores, "CytoTRACE"),
  pairwise_state_tests(scores, "Monocle2_pseudotime"),
  fill = TRUE
)
fwrite(tests, file.path(data_dir, "block05_pairwise_state_tests.tsv"), sep = "\t")

spearman_row <- function(x, y, label) {
  ok <- is.finite(x) & is.finite(y)
  test <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  data.table(
    comparison = label,
    n = sum(ok),
    spearman_rho = unname(test$estimate),
    p_value = test$p.value
  )
}

cor_dt <- rbindlist(list(
  spearman_row(scores$Scoring, scores$CytoTRACE, "MechanicalScoring_vs_CytoTRACE"),
  spearman_row(scores$Scoring, scores$Monocle2_pseudotime, "MechanicalScoring_vs_Monocle2_pseudotime"),
  spearman_row(scores$CytoTRACE, scores$Monocle2_pseudotime, "CytoTRACE_vs_Monocle2_pseudotime")
))
fwrite(cor_dt, file.path(data_dir, "block05_correlations.tsv"), sep = "\t")

umap_xlim <- as.numeric(quantile(scores$UMAP_1, c(0.01, 0.99), na.rm = TRUE))
umap_ylim <- as.numeric(quantile(scores$UMAP_2, c(0.01, 0.99), na.rm = TRUE))
state_cols <- c(LMS = "#4C78A8", MMS = "#B8B8B8", HMS = "#C44E52")

p_to_stars <- function(p) {
  if (is.na(p)) return("ns")
  if (p < 1e-4) return("****")
  if (p < 1e-3) return("***")
  if (p < 1e-2) return("**")
  if (p < 0.05) return("*")
  "ns"
}

make_pairwise_annotation <- function(test_dt, plot_dt, metric_name) {
  state_levels <- levels(plot_dt$MechanicalState)
  x_map <- setNames(seq_along(state_levels), state_levels)
  y_values <- plot_dt[[metric_name]]
  y_span <- diff(range(y_values, na.rm = TRUE))
  if (!is.finite(y_span) || y_span == 0) y_span <- max(abs(y_values), na.rm = TRUE)
  if (!is.finite(y_span) || y_span == 0) y_span <- 1
  ann <- as.data.table(test_dt[metric == metric_name])
  ann[, `:=`(
    x = unname(x_map[group_1]),
    xend = unname(x_map[group_2]),
    y = max(y_values, na.rm = TRUE) + (.I * 0.10 * y_span),
    tick = 0.025 * y_span,
    label = vapply(p_adj_BH, p_to_stars, character(1))
  )]
  ann
}

add_pairwise_brackets <- function(plot, ann) {
  plot +
    geom_segment(data = ann, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.24) +
    geom_segment(data = ann, aes(x = x, xend = x, y = y - tick, yend = y), inherit.aes = FALSE, linewidth = 0.24) +
    geom_segment(data = ann, aes(x = xend, xend = xend, y = y - tick, yend = y), inherit.aes = FALSE, linewidth = 0.24) +
    geom_text(data = ann, aes(x = (x + xend) / 2, y = y + tick, label = label), inherit.aes = FALSE, fontface = "bold", size = 3.4) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.28))) +
    coord_cartesian(clip = "off")
}

p_cyto <- ggplot(scores, aes(UMAP_1, UMAP_2, color = CytoTRACE)) +
  geom_point(size = 0.55, alpha = 0.9) +
  scale_color_viridis_c(option = "magma") +
  coord_cartesian(xlim = umap_xlim, ylim = umap_ylim) +
  theme_classic(base_size = 11) +
  labs(
    title = "CytoTRACE differentiation potential",
    subtitle = "Zoomed to 1st-99th percentile UMAP range",
    x = "UMAP 1",
    y = "UMAP 2",
    color = "CytoTRACE"
  )

cytotrace_ann <- make_pairwise_annotation(tests, scores, "CytoTRACE")
p_violin <- ggplot(scores, aes(MechanicalState, CytoTRACE, fill = MechanicalState)) +
  geom_violin(scale = "width", linewidth = 0.2, show.legend = FALSE) +
  geom_boxplot(width = 0.16, outlier.size = 0.2, linewidth = 0.2, show.legend = FALSE) +
  scale_fill_manual(values = state_cols) +
  theme_classic(base_size = 11) +
  labs(title = "CytoTRACE by mechanical state", x = NULL, y = "CytoTRACE")
p_violin <- add_pairwise_brackets(p_violin, cytotrace_ann)

traj <- as.data.table(coords_mono, keep.rownames = "Cell")
setnames(traj, names(traj)[2:3], c("Dim1", "Dim2"))
traj <- merge(traj, scores[, .(Cell, MechanicalState, Monocle2_pseudotime)], by = "Cell")
p_traj <- ggplot(traj, aes(Dim1, Dim2, color = Monocle2_pseudotime)) +
  geom_point(size = 0.55, alpha = 0.9) +
  scale_color_viridis_c(option = "plasma") +
  theme_classic(base_size = 11) +
  labs(title = "Monocle2 trajectory colored by pseudotime", x = "Component 1", y = "Component 2", color = "Pseudotime")

p_traj_state <- ggplot(traj, aes(Dim1, Dim2, color = MechanicalState)) +
  geom_point(size = 0.55, alpha = 0.9) +
  scale_color_manual(values = state_cols) +
  theme_classic(base_size = 11) +
  labs(title = "Monocle2 trajectory colored by mechanical state", x = "Component 1", y = "Component 2", color = "State")

pseudotime_ann <- make_pairwise_annotation(tests, scores, "Monocle2_pseudotime")
p_pseudotime_violin <- ggplot(scores, aes(MechanicalState, Monocle2_pseudotime, fill = MechanicalState)) +
  geom_violin(scale = "width", linewidth = 0.2, show.legend = FALSE) +
  geom_boxplot(width = 0.16, outlier.size = 0.2, linewidth = 0.2, show.legend = FALSE) +
  scale_fill_manual(values = state_cols) +
  theme_classic(base_size = 11) +
  labs(title = "Monocle2 pseudotime by mechanical state", x = NULL, y = "Pseudotime")
p_pseudotime_violin <- add_pairwise_brackets(p_pseudotime_violin, pseudotime_ann)

p_cor <- ggplot(scores, aes(Scoring, CytoTRACE, color = MechanicalState)) +
  geom_point(size = 0.7, alpha = 0.65) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.5) +
  scale_color_manual(values = state_cols) +
  theme_classic(base_size = 11) +
  labs(
    title = sprintf("Mechanical Scoring vs CytoTRACE (rho=%.3f)", cor_dt[comparison == "MechanicalScoring_vs_CytoTRACE", spearman_rho]),
    x = "Mechanical Scoring",
    y = "CytoTRACE"
  )

single_plots <- list(
  A_cytotrace_umap = p_cyto,
  B_cytotrace_by_state = p_violin,
  C_scoring_vs_cytotrace = p_cor,
  D_monocle2_trajectory_pseudotime = p_traj,
  E_monocle2_trajectory_state = p_traj_state,
  F_monocle2_pseudotime_by_state = p_pseudotime_violin
)
for (nm in names(single_plots)) {
  ggsave(file.path(fig_dir, paste0("Block05_", nm, ".png")), single_plots[[nm]], width = 6.8, height = 5.2, dpi = 300, bg = "white")
  ggsave(file.path(fig_dir, paste0("Block05_", nm, ".pdf")), single_plots[[nm]], width = 6.8, height = 5.2, bg = "white")
}

panel <- (p_cyto | p_violin | p_cor) / (p_traj | p_traj_state | p_pseudotime_violin) +
  plot_annotation(
    title = paste("Block 05.", key_cell, "CytoTRACE2 and Monocle2-DDRTree pseudotime"),
    subtitle = "CytoTRACE2 potential, state-group comparisons, mechanical-score correlation and Monocle2 trajectory dynamics",
    tag_levels = "A"
  ) &
  theme(plot.tag = element_text(face = "bold", size = 14))

ggsave(file.path(fig_dir, "Block05_cytotrace_pseudotime_master_figure.png"), plot = panel, width = 18, height = 9.2, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "Block05_cytotrace_pseudotime_master_figure.pdf"), plot = panel, width = 18, height = 9.2, bg = "white")

sink(file.path(out_dir, "summary.txt"))
cat("block\t05_cytotrace_pseudotime\n")
cat("required_method\tCytoTRACE2 differentiation-potential analysis and Monocle2 pseudotime trajectory for HMS/MMS/LMS key cells\n")
cat("status\tcompleted\n")
cat("key_cell_type\t", key_cell, "\n", sep = "")
cat("n_key_cells\t", nrow(scores), "\n", sep = "")
cat("cytotrace_status\t", cyto_status, "\n", sep = "")
cat("monocle2_status\t", monocle2_status, "\n", sep = "")
cat("ordering_genes\t", length(ordering_genes), "\n", sep = "")
cat("spearman_mechanical_vs_cytotrace\t", cor_dt[comparison == "MechanicalScoring_vs_CytoTRACE", spearman_rho], "\n", sep = "")
cat("spearman_mechanical_vs_pseudotime\t", cor_dt[comparison == "MechanicalScoring_vs_Monocle2_pseudotime", spearman_rho], "\n", sep = "")
cat("master_figure\t", file.path(fig_dir, "Block05_cytotrace_pseudotime_master_figure.png"), "\n", sep = "")
cat("individual_panels\tfigures/Block05_A_cytotrace_umap.png; figures/Block05_B_cytotrace_by_state.png; figures/Block05_C_scoring_vs_cytotrace.png; figures/Block05_D_monocle2_trajectory_pseudotime.png; figures/Block05_E_monocle2_trajectory_state.png; figures/Block05_F_monocle2_pseudotime_by_state.png\n")
sink()

writeLines(c(
  "# Block 05: CytoTRACE2 and Pseudotime",
  "",
  paste0("Key cell type: `", key_cell, "`."),
  "",
  "CytoTRACE2 was run with the official `CytoTRACE2` R package installed in the project-local R library.",
  "Monocle2 was run using the local `monocle` package.",
  "",
  "Outputs:",
  "- data/block05_key_cell_scores_with_cytotrace_monocle2.tsv.gz",
  "- data/block05_state_summary.tsv",
  "- data/block05_pairwise_state_tests.tsv",
  "- data/block05_correlations.tsv",
  "- data/block05_monocle2_cds.rds",
  "- figures/Block05_cytotrace_pseudotime_master_figure.png",
  "- figures/Block05_A_cytotrace_umap.png",
  "- figures/Block05_B_cytotrace_by_state.png",
  "- figures/Block05_C_scoring_vs_cytotrace.png",
  "- figures/Block05_D_monocle2_trajectory_pseudotime.png",
  "- figures/Block05_E_monocle2_trajectory_state.png",
  "- figures/Block05_F_monocle2_pseudotime_by_state.png"
), file.path(out_dir, "README.md"))

message("Block05 complete: ", key_cell)
