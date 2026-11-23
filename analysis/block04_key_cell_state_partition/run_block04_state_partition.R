#!/usr/bin/env Rscript
# Block04: quartile HMS/MMS/LMS partition of the key cell and downstream tests.

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(data.table)
  library(ggplot2)
  library(patchwork)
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

out_dir <- file.path(proj_dir, "results/block04_key_cell_state_partition")
data_dir <- file.path(out_dir, "data")
fig_dir <- file.path(out_dir, "figures")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

obsolete_outputs <- c(
  file.path(data_dir, c(
    "block04_milor_error.txt",
    "block04_roe_enrichment.tsv",
    "block04_state_by_site.tsv"
  )),
  file.path(fig_dir, c(
    "Block04_A_B_full_original_umap_coordinates.pdf",
    "Block04_A_B_full_original_umap_coordinates.png",
    "Block04_A_score.pdf",
    "Block04_A_score.png",
    "Block04_B_state.pdf",
    "Block04_B_state.png",
    "Block04_C_histogram.pdf",
    "Block04_C_histogram.png",
    "Block04_D_site_composition.pdf",
    "Block04_D_site_composition.png",
    "Block04_E_roe.pdf",
    "Block04_E_roe.png",
    "Block04_F_hms_up_degs.pdf",
    "Block04_F_hms_up_degs.png",
    "Block04_key_cell_state_partition_zoomed_AB.png",
    "Block04_panel_D_state_composition_by_site.pdf",
    "Block04_panel_D_state_composition_by_site.png",
    "Block04_panel_E_RoE_enrichment.pdf",
    "Block04_panel_E_RoE_enrichment.png",
    "Block04_supplement_state_composition_by_site.pdf",
    "Block04_supplement_state_composition_by_site.png"
  ))
)
unlink(obsolete_outputs[file.exists(obsolete_outputs)])

save_plot_pair <- function(plot, basename, width, height, dpi = 300) {
  ggsave(file.path(fig_dir, paste0(basename, ".pdf")), plot, width = width, height = height, dpi = dpi, bg = "white")
  ggsave(file.path(fig_dir, paste0(basename, ".png")), plot, width = width, height = height, dpi = dpi, bg = "white")
}

block01_rds <- file.path(proj_dir, "results/block01_scrna_processing_annotation/data/block01_seurat_object.rds")
block03_scores <- file.path(proj_dir, "results/block03_multi_algorithm_mechanical_activity/data/block03_mechanical_activity_scores_per_cell.tsv.gz")
key_cell_path <- file.path(proj_dir, "results/block03_multi_algorithm_mechanical_activity/data/block03_key_cell_candidate.txt")

if (!file.exists(block01_rds)) stop("Missing Block01 Seurat object.", call. = FALSE)
if (!file.exists(block03_scores)) stop("Missing Block03 mechanical scores.", call. = FALSE)
if (!file.exists(key_cell_path)) stop("Missing Block03 key-cell candidate.", call. = FALSE)

key_cell <- trimws(readLines(key_cell_path, n = 1))
scores <- fread(block03_scores)
key_scores <- scores[celltype == key_cell]
if (nrow(key_scores) < 100) stop("Too few key cells for state partition: ", key_cell, call. = FALSE)
if ("extended_site_group" %in% names(key_scores)) key_scores[, extended_site_group := NULL]

q25 <- as.numeric(quantile(key_scores$Scoring, 0.25, na.rm = TRUE))
q75 <- as.numeric(quantile(key_scores$Scoring, 0.75, na.rm = TRUE))
key_scores[, MechanicalState := fifelse(Scoring < q25, "LMS", fifelse(Scoring > q75, "HMS", "MMS"))]
key_scores[, MechanicalState := factor(MechanicalState, levels = c("LMS", "MMS", "HMS"))]
key_scores[, disease_group := fifelse(site == "Normal", "Control", fifelse(site == "Tumor", "HCC", NA_character_))]
key_scores[, disease_group := factor(disease_group, levels = c("Control", "HCC"))]

fwrite(key_scores, file.path(data_dir, "block04_key_cell_scores_with_states.tsv.gz"), sep = "\t")

state_counts <- key_scores[, .(n_cells = .N), by = MechanicalState]
state_counts[, MechanicalState := factor(MechanicalState, levels = c("LMS", "MMS", "HMS"))]
state_counts[, fraction := n_cells / sum(n_cells)]
fwrite(state_counts, file.path(data_dir, "block04_state_counts.tsv"), sep = "\t")

hcc_control_scores <- key_scores[!is.na(disease_group)]
hcc_control_scores[, disease_group := factor(disease_group, levels = c("Control", "HCC"))]
state_by_group <- hcc_control_scores[, .(n_cells = .N), by = .(disease_group, MechanicalState)]
state_by_group[, group_total := sum(n_cells), by = disease_group]
state_by_group[, fraction_in_group := n_cells / group_total]
state_by_group[, MechanicalState := factor(MechanicalState, levels = c("LMS", "MMS", "HMS"))]
fwrite(state_by_group, file.path(data_dir, "block04_state_by_hcc_control_group.tsv"), sep = "\t")

group_obs <- xtabs(~ MechanicalState + disease_group, data = hcc_control_scores)
group_exp <- outer(rowSums(group_obs), colSums(group_obs)) / sum(group_obs)
group_roe_mat <- group_obs / group_exp
group_roe_dt <- as.data.table(as.table(group_roe_mat))
setnames(group_roe_dt, c("MechanicalState", "disease_group", "RoE"))
group_roe_dt[, MechanicalState := factor(MechanicalState, levels = c("LMS", "MMS", "HMS"))]
group_roe_dt[, disease_group := factor(disease_group, levels = c("Control", "HCC"))]
group_roe_dt[, observed := as.numeric(group_obs[cbind(as.character(MechanicalState), as.character(disease_group))])]
group_roe_dt[, expected := as.numeric(group_exp[cbind(as.character(MechanicalState), as.character(disease_group))])]
group_roe_dt[, p_value := {
  sapply(seq_len(.N), function(i) {
    st <- as.character(MechanicalState[i])
    dg <- as.character(disease_group[i])
    a <- sum(hcc_control_scores$MechanicalState == st & hcc_control_scores$disease_group == dg, na.rm = TRUE)
    b <- sum(hcc_control_scores$MechanicalState != st & hcc_control_scores$disease_group == dg, na.rm = TRUE)
    c <- sum(hcc_control_scores$MechanicalState == st & hcc_control_scores$disease_group != dg, na.rm = TRUE)
    d <- sum(hcc_control_scores$MechanicalState != st & hcc_control_scores$disease_group != dg, na.rm = TRUE)
    fisher.test(matrix(c(a, b, c, d), nrow = 2))$p.value
  })
}]
group_roe_dt[, p_adj_BH := p.adjust(p_value, method = "BH")]
fwrite(group_roe_dt, file.path(data_dir, "block04_roe_hcc_control_enrichment.tsv"), sep = "\t")

message("Reading Block01 Seurat object and assigning key-cell states...")
so <- readRDS(block01_rds)
DefaultAssay(so) <- "RNA"
key_cells <- key_scores$Cell
key_so <- subset(so, cells = key_cells)
state_vec <- key_scores$MechanicalState
names(state_vec) <- key_scores$Cell
score_vec <- key_scores$Scoring
names(score_vec) <- key_scores$Cell
disease_vec <- as.character(key_scores$disease_group)
names(disease_vec) <- key_scores$Cell
key_so$MechanicalState <- state_vec[colnames(key_so)]
key_so$MechanicalScoring <- score_vec[colnames(key_so)]
key_so$disease_group <- disease_vec[colnames(key_so)]
Idents(key_so) <- "MechanicalState"
saveRDS(key_so, file.path(data_dir, "block04_key_cell_seurat_with_states.rds"))

message("Running Seurat FindMarkers HMS vs LMS...")
deg <- FindMarkers(
  key_so,
  ident.1 = "HMS",
  ident.2 = "LMS",
  assay = "RNA",
  slot = "data",
  test.use = "wilcox",
  logfc.threshold = 0.25,
  min.pct = 0.1,
  only.pos = FALSE
)
deg <- as.data.table(deg, keep.rownames = "gene")
setorder(deg, p_val_adj, -avg_log2FC)
hms_up <- deg[avg_log2FC > 0 & p_val_adj < 0.05]
fwrite(deg, file.path(data_dir, "block04_hms_vs_lms_deg.tsv"), sep = "\t")
fwrite(hms_up, file.path(data_dir, "block04_hms_upregulated_deg.tsv"), sep = "\t")
fwrite(head(hms_up, 200), file.path(data_dir, "block04_hms_upregulated_deg_top200.tsv"), sep = "\t")

message("Running Seurat FindAllMarkers across LMS/MMS/HMS states...")
state_markers <- FindAllMarkers(
  key_so,
  assay = "RNA",
  slot = "data",
  test.use = "wilcox",
  logfc.threshold = 0.25,
  min.pct = 0.1,
  only.pos = TRUE
)
state_markers <- as.data.table(state_markers)
setorder(state_markers, cluster, p_val_adj, -avg_log2FC)
fwrite(state_markers, file.path(data_dir, "block04_state_findallmarkers.tsv"), sep = "\t")

milo_file <- file.path(data_dir, "block04_milor_neighborhood_DA.tsv")
milo_status <- "not_run_miloR_not_installed"
if (file.exists(milo_file)) invisible(file.remove(milo_file))
if (requireNamespace("miloR", quietly = TRUE) && requireNamespace("SingleCellExperiment", quietly = TRUE)) {
  milo_status <- tryCatch({
    suppressPackageStartupMessages({
      library(miloR)
      library(SingleCellExperiment)
    })
    milo_cells <- hcc_control_scores$Cell
    milo_so <- subset(key_so, cells = milo_cells)
    milo_so$disease_group <- factor(milo_so$disease_group, levels = c("Control", "HCC"))
    sce <- as.SingleCellExperiment(milo_so)
    pca <- Embeddings(milo_so, reduction = "pca")
    pca <- pca[colnames(milo_so), seq_len(min(30, ncol(pca))), drop = FALSE]
    SingleCellExperiment::reducedDim(sce, "PCA") <- pca
    milo <- Milo(sce)
    milo <- buildGraph(milo, k = 30, d = ncol(pca), reduced.dim = "PCA")
    milo <- makeNhoods(milo, prop = 0.1, k = 30, d = ncol(pca), refined = TRUE, reduced_dims = "PCA")
    meta_df <- as.data.frame(colData(milo))
    meta_df$sample <- milo_so$sample
    meta_df$disease_group <- milo_so$disease_group
    milo <- countCells(milo, meta.data = meta_df, sample = "sample")
    design <- unique(meta_df[, c("sample", "disease_group")])
    design <- design[!is.na(design$disease_group), , drop = FALSE]
    rownames(design) <- design$sample
    milo <- calcNhoodDistance(milo, d = ncol(pca), reduced.dim = "PCA")
    da <- testNhoods(milo, design = ~ disease_group, design.df = design)
    fwrite(as.data.table(da), milo_file, sep = "\t")
    "completed"
  }, error = function(e) {
    msg <- paste0("failed: ", conditionMessage(e))
    writeLines(msg, file.path(data_dir, "block04_milor_error.txt"))
    msg
  })
}

umap_xlim <- as.numeric(quantile(key_scores$UMAP_1, c(0.01, 0.99), na.rm = TRUE))
umap_ylim <- as.numeric(quantile(key_scores$UMAP_2, c(0.01, 0.99), na.rm = TRUE))

p_score <- ggplot(key_scores, aes(UMAP_1, UMAP_2, color = Scoring)) +
  geom_point(size = 0.35, alpha = 0.85) +
  scale_color_viridis_c(option = "magma") +
  coord_equal(xlim = umap_xlim, ylim = umap_ylim) +
  theme_classic(base_size = 11) +
  labs(
    title = paste(key_cell, "mechanical Scoring"),
    subtitle = "Zoomed to 1st-99th percentile UMAP range",
    x = "UMAP 1",
    y = "UMAP 2",
    color = "Scoring"
  )

p_state <- ggplot(key_scores, aes(UMAP_1, UMAP_2, color = MechanicalState)) +
  geom_point(size = 0.35, alpha = 0.85) +
  scale_color_manual(values = c(LMS = "#4C78A8", MMS = "#B8B8B8", HMS = "#C44E52")) +
  guides(color = guide_legend(override.aes = list(size = 3.8, alpha = 1))) +
  coord_equal(xlim = umap_xlim, ylim = umap_ylim) +
  theme_classic(base_size = 11) +
  labs(
    title = "Quartile-defined LMS/MMS/HMS states",
    subtitle = "Zoomed to 1st-99th percentile UMAP range",
    x = "UMAP 1",
    y = "UMAP 2"
  )

p_hist <- ggplot(key_scores, aes(Scoring, fill = MechanicalState)) +
  geom_histogram(bins = 60, color = "white", linewidth = 0.1) +
  geom_vline(xintercept = c(q25, q75), linetype = "dashed") +
  scale_fill_manual(values = c(LMS = "#4C78A8", MMS = "#B8B8B8", HMS = "#C44E52")) +
  theme_classic(base_size = 11) +
  labs(title = "Mechanical Scoring quartile cutoffs", subtitle = sprintf("Q25=%.3f; Q75=%.3f", q25, q75), x = "Mechanical Scoring", y = "Cells")

p_group <- ggplot(state_by_group, aes(disease_group, fraction_in_group, fill = MechanicalState)) +
  geom_col(position = "fill", color = "white", linewidth = 0.2) +
  scale_fill_manual(values = c(LMS = "#4C78A8", MMS = "#B8B8B8", HMS = "#C44E52")) +
  theme_classic(base_size = 11) +
  labs(title = "State composition in HCC vs Control", x = NULL, y = "Fraction")

# 严谨统计：Chi-square 整体 + 每 state prop.test 单独星号
sbg_wide <- dcast(state_by_group, MechanicalState ~ disease_group,
                  value.var = "n_cells", fill = 0)
chi_mat <- as.matrix(sbg_wide[, -1])
rownames(chi_mat) <- as.character(sbg_wide$MechanicalState)
chi_res <- chisq.test(chi_mat)
chi_lab <- sprintf("Chi-sq p = %s",
                   ifelse(chi_res$p.value < 0.001,
                          formatC(chi_res$p.value, format = "e", digits = 2),
                          sprintf("%.3f", chi_res$p.value)))
n_per_grp <- state_by_group[, .(n = sum(n_cells)), by = disease_group]
n_total <- setNames(n_per_grp$n, n_per_grp$disease_group)
prop_lab <- sapply(levels(state_by_group$MechanicalState), function(st) {
  sub <- state_by_group[MechanicalState == st]
  k <- setNames(sub$n_cells, as.character(sub$disease_group))
  for (g in c("Control","HCC")) if (is.na(k[g])) k[g] <- 0
  pt <- suppressWarnings(tryCatch(
    prop.test(c(k["Control"], k["HCC"]),
              c(n_total["Control"], n_total["HCC"])),
    error = function(e) NULL))
  p <- if (is.null(pt)) NA else pt$p.value
  if (is.na(p)) "ns"
  else if (p < 0.0001) "****"
  else if (p < 0.001) "***"
  else if (p < 0.01) "**"
  else if (p < 0.05) "*" else "ns"
})
state_lab_df <- state_by_group[disease_group == "HCC"][order(MechanicalState)]
state_lab_df[, ypos := cumsum(fraction_in_group) - fraction_in_group / 2]
state_lab_df[, sig := prop_lab[as.character(MechanicalState)]]

p_group <- p_group +
  geom_text(data = state_lab_df, aes(x = 2.45, y = ypos, label = sig),
            inherit.aes = FALSE, fontface = "bold", size = 5,
            color = "black", hjust = 0) +
  scale_x_discrete(expand = expansion(add = c(0.5, 1.2))) +
  labs(subtitle = paste0("Overall ", chi_lab,
                         " | per-state stars = prop.test (Control vs HCC)")) +
  theme(plot.subtitle = element_text(size = 9, color = "grey30", face = "italic"))

p_roe <- ggplot(group_roe_dt, aes(disease_group, MechanicalState, fill = RoE)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", RoE)), size = 3) +
  scale_fill_gradient2(low = "#4C78A8", mid = "white", high = "#C44E52", midpoint = 1) +
  theme_classic(base_size = 11) +
  labs(title = "Ro/e enrichment in HCC vs Control", x = NULL, y = NULL, fill = "Ro/e")

if (file.exists(milo_file)) {
  milo_dt <- fread(milo_file)
  if (all(c("logFC", "SpatialFDR") %in% names(milo_dt))) {
    milo_dt[, neg_log10_spatialFDR := -log10(pmax(SpatialFDR, 1e-300))]
    milo_dt[, DA := SpatialFDR < 0.05]
    p_milo <- ggplot(milo_dt, aes(logFC, neg_log10_spatialFDR, color = DA)) +
      geom_point(size = 1.8, alpha = 0.85) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.35) +
      geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35) +
      scale_color_manual(values = c(`TRUE` = "#C44E52", `FALSE` = "#7F7F7F")) +
      theme_classic(base_size = 10) +
      labs(title = "MiloR neighborhood DA", x = "logFC (HCC vs Control)", y = "-log10 spatial FDR", color = "FDR<0.05")
  } else {
    p_milo <- ggplot() +
      annotate("text", x = 0, y = 0, label = "MiloR output found\nbut expected columns are absent", size = 4) +
      theme_void(base_size = 11) +
      labs(title = "MiloR neighborhood DA")
  }
} else {
  p_milo <- ggplot() +
    annotate("text", x = 0, y = 0, label = milo_status, size = 4) +
    theme_void(base_size = 11) +
    labs(title = "MiloR neighborhood DA")
}

p_deg <- head(hms_up, 20)
p_deg_plot <- ggplot(p_deg, aes(avg_log2FC, reorder(gene, avg_log2FC), color = -log10(p_val_adj + 1e-300))) +
  geom_point(size = 2) +
  scale_color_viridis_c(option = "plasma") +
  theme_classic(base_size = 10) +
  labs(title = "Top HMS-upregulated DEGs", x = "avg_log2FC (HMS vs LMS)", y = NULL, color = "-log10(FDR)")

deg_landscape <- copy(deg)
deg_landscape[, delta_pct := pct.1 - pct.2]
deg_landscape[, DEG_direction := fifelse(p_val_adj < 0.05 & avg_log2FC > 0, "HMS-up", fifelse(p_val_adj < 0.05 & avg_log2FC < 0, "LMS-up", "NS"))]
p_deg_landscape <- ggplot(deg_landscape, aes(delta_pct, avg_log2FC, color = DEG_direction)) +
  geom_point(size = 0.8, alpha = 0.45) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.25) +
  scale_color_manual(values = c("HMS-up" = "#C44E52", "LMS-up" = "#4C78A8", "NS" = "#B8B8B8")) +
  guides(color = guide_legend(override.aes = list(size = 3.8, alpha = 1))) +
  theme_classic(base_size = 10) +
  labs(title = "HMS vs LMS DEG landscape", x = "Delta percent expressed", y = "avg_log2FC", color = NULL)

p_marker_counts <- state_markers[, .N, by = cluster]
p_marker_counts[, cluster := factor(cluster, levels = c("LMS", "MMS", "HMS"))]
p_marker_count_plot <- ggplot(p_marker_counts, aes(cluster, N, fill = cluster)) +
  geom_col(width = 0.7, color = "white", linewidth = 0.2) +
  geom_text(aes(label = N), vjust = -0.3, size = 3) +
  scale_fill_manual(values = c(LMS = "#4C78A8", MMS = "#B8B8B8", HMS = "#C44E52")) +
  theme_classic(base_size = 10) +
  theme(legend.position = "none") +
  labs(title = "FindAllMarkers positive markers", x = NULL, y = "Markers")

save_plot_pair(p_score, "Block04_panel_A_key_cell_mechanical_scoring_UMAP", width = 7, height = 6)
save_plot_pair(p_state, "Block04_panel_B_LMS_MMS_HMS_state_UMAP", width = 7, height = 6)
save_plot_pair(p_hist, "Block04_panel_C_quartile_cutoff_histogram", width = 7, height = 5.5)
save_plot_pair(p_group, "Block04_panel_D_HCC_control_state_composition", width = 7, height = 5.5)
save_plot_pair(p_roe, "Block04_panel_E_RoE_HCC_control_enrichment", width = 7, height = 5.5)
save_plot_pair(p_milo, "Block04_panel_F_MiloR_neighborhood_DA", width = 7, height = 5.5)
save_plot_pair(p_deg_plot, "Block04_panel_G_top_HMS_upregulated_DEGs", width = 7, height = 5.5)
save_plot_pair(p_deg_landscape, "Block04_panel_H_HMS_vs_LMS_DEG_landscape", width = 7, height = 5.5)
save_plot_pair(p_marker_count_plot, "Block04_panel_I_state_FindAllMarkers_counts", width = 6, height = 5.5)

panel <- (p_score | p_state | p_hist) / (p_group | p_roe | p_milo) / (p_deg_plot | p_deg_landscape | p_marker_count_plot) +
  plot_annotation(
    title = paste("Block 04.", key_cell, "HMS/MMS/LMS mechanical-state partition"),
    subtitle = paste0("Quartile states from Block03 Scoring; MiloR status: ", milo_status, "; UMAP panels zoomed for key-cell subset readability"),
    tag_levels = "A"
  ) &
  theme(plot.tag = element_text(face = "bold", size = 14))

ggsave(file.path(fig_dir, "Block04_key_cell_state_partition_master_figure.png"), panel, width = 18, height = 15, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "Block04_key_cell_state_partition_master_figure.pdf"), panel, width = 18, height = 15, bg = "white")

sink(file.path(out_dir, "summary.txt"))
cat("block\t04_key_cell_state_partition\n")
cat("required_method\tQuartile LMS/MMS/HMS key-cell partition, HCC-vs-Control Ro/e, MiloR neighborhood DA, Seurat FindMarkers HMS_vs_LMS, Seurat FindAllMarkers across states\n")
cat("status\tcompleted\n")
cat("key_cell_type\t", key_cell, "\n", sep = "")
cat("n_key_cells\t", nrow(key_scores), "\n", sep = "")
cat("n_hcc_control_key_cells\t", nrow(hcc_control_scores), "\n", sep = "")
cat("Q25_threshold\t", q25, "\n", sep = "")
cat("Q75_threshold\t", q75, "\n", sep = "")
cat("LMS_count\t", state_counts[MechanicalState == "LMS", n_cells], "\n", sep = "")
cat("MMS_count\t", state_counts[MechanicalState == "MMS", n_cells], "\n", sep = "")
cat("HMS_count\t", state_counts[MechanicalState == "HMS", n_cells], "\n", sep = "")
cat("miloR_status\t", milo_status, "\n", sep = "")
cat("hcc_vs_control_definition\tTumor=HCC; Normal=Control\n")
cat("n_hms_vs_lms_deg\t", nrow(deg), "\n", sep = "")
cat("n_hms_upregulated_deg_FDR_lt_0.05\t", nrow(hms_up), "\n", sep = "")
cat("n_state_positive_markers_FindAllMarkers\t", nrow(state_markers), "\n", sep = "")
cat("master_figure\t", file.path(fig_dir, "Block04_key_cell_state_partition_master_figure.png"), "\n", sep = "")
cat("individual_panels\tfigures/Block04_panel_A_key_cell_mechanical_scoring_UMAP.png; figures/Block04_panel_B_LMS_MMS_HMS_state_UMAP.png; figures/Block04_panel_C_quartile_cutoff_histogram.png; figures/Block04_panel_D_HCC_control_state_composition.png; figures/Block04_panel_E_RoE_HCC_control_enrichment.png; figures/Block04_panel_F_MiloR_neighborhood_DA.png; figures/Block04_panel_G_top_HMS_upregulated_DEGs.png; figures/Block04_panel_H_HMS_vs_LMS_DEG_landscape.png; figures/Block04_panel_I_state_FindAllMarkers_counts.png\n")
sink()

writeLines(c(
  "# Block 04: Key Cell State Partition",
  "",
  paste0("Key cell type from Block03: `", key_cell, "`."),
  "",
  "LMS/MMS/HMS states are assigned by quartiles of Block03 composite mechanical Scoring.",
  "",
  "Outputs:",
  "- data/block04_key_cell_scores_with_states.tsv.gz",
  "- data/block04_state_by_hcc_control_group.tsv",
  "- data/block04_roe_hcc_control_enrichment.tsv",
  "- data/block04_milor_neighborhood_DA.tsv",
  "- data/block04_hms_vs_lms_deg.tsv",
  "- data/block04_state_findallmarkers.tsv",
  "- data/block04_hms_upregulated_deg_top200.tsv",
  "- figures/Block04_key_cell_state_partition_master_figure.png",
  "- figures/Block04_panel_A_key_cell_mechanical_scoring_UMAP.png",
  "- figures/Block04_panel_B_LMS_MMS_HMS_state_UMAP.png",
  "- figures/Block04_panel_C_quartile_cutoff_histogram.png",
  "- figures/Block04_panel_D_HCC_control_state_composition.png",
  "- figures/Block04_panel_E_RoE_HCC_control_enrichment.png",
  "- figures/Block04_panel_F_MiloR_neighborhood_DA.png",
  "- figures/Block04_panel_G_top_HMS_upregulated_DEGs.png",
  "- figures/Block04_panel_H_HMS_vs_LMS_DEG_landscape.png",
  "- figures/Block04_panel_I_state_FindAllMarkers_counts.png",
  "",
  "Primary HCC-control comparisons use Tumor = HCC and Normal = Control.",
  "",
  paste0("MiloR status: ", milo_status)
), file.path(out_dir, "README.md"))

message("Block04 complete: ", key_cell)
