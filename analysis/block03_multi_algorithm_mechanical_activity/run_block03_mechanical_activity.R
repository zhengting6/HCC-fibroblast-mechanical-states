#!/usr/bin/env Rscript
# Block03: five-algorithm mechanical activity scoring and key-cell nomination.

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(AUCell)
  library(UCell)
  library(singscore)
  library(GSVA)
})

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
  stop("Cannot locate LIHC project root. Run this script from inside the project.", call. = FALSE)
}

proj_dir <- find_project_root()
setwd(proj_dir)

out_dir <- file.path(proj_dir, "results/block03_multi_algorithm_mechanical_activity")
data_dir <- file.path(out_dir, "data")
fig_dir <- file.path(out_dir, "figures")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

block01_rds <- file.path(proj_dir, "results/block01_scrna_processing_annotation/data/block01_seurat_object.rds")
mrg_path <- file.path(proj_dir, "data/mrg_panel/mechanical_gene_panel.tsv")
block2_tests_path <- file.path(proj_dir, "results/block02_single_cell_trs_like_scoring/data/block02_scpagwas_HCC_vs_control_tests.tsv")
score_cache <- file.path(data_dir, "block03_mechanical_activity_scores_per_cell.tsv.gz")

if (!file.exists(block01_rds)) stop("Missing block01 Seurat object: ", block01_rds, call. = FALSE)
if (!file.exists(mrg_path)) stop("Missing mechanical gene panel: ", mrg_path, call. = FALSE)
if (!file.exists(block2_tests_path)) stop("Missing block02 TRS tests: ", block2_tests_path, call. = FALSE)

zscore <- function(x) {
  s <- sd(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(0, length(x)))
  (x - mean(x, na.rm = TRUE)) / s
}

save_plot_pair <- function(plot, basename, width, height, dpi = 300) {
  ggsave(file.path(fig_dir, paste0(basename, ".pdf")), plot, width = width, height = height, dpi = dpi, bg = "white")
  ggsave(file.path(fig_dir, paste0(basename, ".png")), plot, width = width, height = height, dpi = dpi, bg = "white")
}

p_to_stars <- function(p) {
  if (is.na(p)) return("ns")
  if (p < 1e-4) return("****")
  if (p < 1e-3) return("***")
  if (p < 1e-2) return("**")
  if (p < 5e-2) return("*")
  "ns"
}

score_chunks <- function(expr, genes, chunk_size = 1000, n_cores = 1) {
  cells <- colnames(expr)
  chunks <- split(cells, ceiling(seq_along(cells) / chunk_size))
  out <- vector("list", length(chunks))
  names(out) <- names(chunks)
  auc_rank <- ceiling(0.05 * nrow(expr))

  for (i in seq_along(chunks)) {
    cc <- chunks[[i]]
    message("Scoring chunk ", i, "/", length(chunks), " (", length(cc), " cells)")
    x <- expr[, cc, drop = FALSE]

    rankings <- AUCell_buildRankings(x, plotStats = FALSE, nCores = n_cores, verbose = FALSE)
    auc <- as.numeric(getAUC(AUCell_calcAUC(list(Mechanical = genes), rankings, aucMaxRank = auc_rank, verbose = FALSE))[1, ])

    ss <- as.numeric(gsva(ssgseaParam(x, list(Mechanical = genes), minSize = 5, maxSize = Inf, normalize = TRUE, verbose = FALSE), verbose = FALSE)[1, ])

    ranked <- rankGenes(as.matrix(x))
    sing <- simpleScore(ranked, upSet = genes, centerScore = TRUE)$TotalScore

    out[[i]] <- data.table(
      Cell = cc,
      AUCell = auc,
      singscore = as.numeric(sing),
      ssGSEA = ss
    )
    rm(x, rankings, ranked)
    gc()
  }
  rbindlist(out)
}

sample_tests <- function(dt, value_col) {
  sample_level <- dt[, .(
    sample_mean = mean(get(value_col), na.rm = TRUE),
    n_cells = .N
  ), by = .(sample, patient, disease_group, celltype)]

  sample_level_for_tests <- sample_level[!is.na(disease_group)]
  test_dt <- sample_level_for_tests[, {
    if (length(unique(na.omit(disease_group))) == 2 && all(table(disease_group) > 0)) {
      wt <- wilcox.test(sample_mean ~ disease_group)
      .(
        n_control_samples = sum(disease_group == "Control", na.rm = TRUE),
        n_hcc_samples = sum(disease_group == "HCC", na.rm = TRUE),
        mean_control = mean(sample_mean[disease_group == "Control"], na.rm = TRUE),
        mean_hcc = mean(sample_mean[disease_group == "HCC"], na.rm = TRUE),
        delta_hcc_control = mean(sample_mean[disease_group == "HCC"], na.rm = TRUE) - mean(sample_mean[disease_group == "Control"], na.rm = TRUE),
        p_value = wt$p.value
      )
    } else {
      data.table()
    }
  }, by = celltype]
  test_dt[, p_adj_BH := p.adjust(p_value, method = "BH")]
  list(sample_level = sample_level, tests = test_dt)
}

mrg <- fread(mrg_path)
mrg_genes <- sort(unique(mrg$gene_symbol))
method_cols <- c("AUCell", "UCell", "singscore", "ssGSEA", "AddModuleScore")
z_cols <- paste0(method_cols, "_z")

if (file.exists(score_cache) && !identical(Sys.getenv("BLOCK03_FORCE_RERUN"), "1")) {
  message("Using cached Block03 per-cell mechanical scores: ", score_cache)
  dt <- fread(score_cache)
  previous_summary <- file.path(out_dir, "summary.txt")
  previous_overlap <- NA_integer_
  if (file.exists(previous_summary)) {
    previous_lines <- readLines(previous_summary, warn = FALSE)
    previous_overlap_line <- grep("^mechanical_genes_overlap_scRNA\\t", previous_lines, value = TRUE)
    if (length(previous_overlap_line) > 0) previous_overlap <- suppressWarnings(as.integer(strsplit(previous_overlap_line[1], "\t")[[1]][2]))
  }
  genes <- rep(NA_character_, ifelse(is.na(previous_overlap), length(mrg_genes), previous_overlap))
} else {
  message("Reading Block01 object...")
  so <- readRDS(block01_rds)
  DefaultAssay(so) <- "RNA"
  if (!"celltype" %in% colnames(so@meta.data)) stop("Block01 object lacks celltype metadata.", call. = FALSE)

  genes <- intersect(mrg_genes, rownames(so))
  if (length(genes) < 100) stop("Too few mechanical genes overlap scRNA matrix.", call. = FALSE)

  expr <- tryCatch(
    SeuratObject::GetAssayData(so, assay = "RNA", layer = "data"),
    error = function(e) SeuratObject::GetAssayData(so, assay = "RNA", slot = "data")
  )

  message("Running true UCell...")
  so <- AddModuleScore_UCell(
    so,
    features = list(Mechanical = genes),
    assay = "RNA",
    slot = "data",
    ncores = as.integer(Sys.getenv("BLOCK03_N_CORES", "2")),
    name = NULL
  )
  if (!"Mechanical" %in% colnames(so@meta.data)) stop("UCell did not write expected Mechanical score.", call. = FALSE)
  so$UCell <- so$Mechanical

  message("Running true Seurat AddModuleScore...")
  so <- AddModuleScore(so, features = list(genes), assay = "RNA", name = "AddModuleScore", search = FALSE)

  message("Running true AUCell, singscore, and GSVA/ssGSEA in chunks...")
  chunk_size <- as.integer(Sys.getenv("BLOCK03_CHUNK_SIZE", "1000"))
  if (is.na(chunk_size) || chunk_size < 100) chunk_size <- 1000
  chunk_scores <- score_chunks(expr, genes, chunk_size = chunk_size, n_cores = as.integer(Sys.getenv("BLOCK03_N_CORES", "2")))

  meta <- as.data.table(so@meta.data, keep.rownames = "Cell")
  umap <- as.data.table(Embeddings(so, reduction = "umap"), keep.rownames = "Cell")
  setnames(umap, names(umap)[2:3], c("UMAP_1", "UMAP_2"))

  dt <- merge(meta, chunk_scores, by = "Cell", sort = FALSE)
  dt <- merge(dt, umap, by = "Cell", sort = FALSE)
  dt[, AddModuleScore := AddModuleScore1]
  for (m in method_cols) dt[, paste0(m, "_z") := zscore(get(m))]
  dt[, Scoring := rowMeans(.SD, na.rm = TRUE), .SDcols = z_cols]
}

dt[, disease_group := fifelse(site == "Normal", "Control", fifelse(site == "Tumor", "HCC", NA_character_))]
dt[, disease_group := factor(disease_group, levels = c("Control", "HCC"))]
dt[, extended_site_group := fifelse(site == "Normal", "Control", fifelse(site %in% c("Tumor", "PVTT", "Lymph"), "HCC_related", NA_character_))]

if (!all(z_cols %in% names(dt))) {
  for (m in method_cols) dt[, paste0(m, "_z") := zscore(get(m))]
  dt[, Scoring := rowMeans(.SD, na.rm = TRUE), .SDcols = z_cols]
}

keep_cols <- c("Cell", "sample", "site", "disease_group", "extended_site_group", "patient", "celltype", "UMAP_1", "UMAP_2", method_cols, z_cols, "Scoring")
fwrite(dt[, ..keep_cols], score_cache, sep = "\t")

celltype_summary <- dt[, .(
  n_cells = .N,
  mean_scoring = mean(Scoring, na.rm = TRUE),
  median_scoring = median(Scoring, na.rm = TRUE),
  q1_scoring = quantile(Scoring, 0.25, na.rm = TRUE),
  q3_scoring = quantile(Scoring, 0.75, na.rm = TRUE)
), by = celltype][order(-mean_scoring)]
fwrite(celltype_summary, file.path(data_dir, "block03_celltype_scoring_summary.tsv"), sep = "\t")

method_summary <- rbindlist(lapply(c(method_cols, "Scoring"), function(m) {
  dt[, .(
    n_cells = .N,
    mean_score = mean(get(m), na.rm = TRUE),
    median_score = median(get(m), na.rm = TRUE)
  ), by = celltype][, method := m]
}), use.names = TRUE)
fwrite(method_summary, file.path(data_dir, "block03_method_celltype_summary.tsv"), sep = "\t")

st <- sample_tests(dt, "Scoring")
fwrite(st$sample_level, file.path(data_dir, "block03_sample_level_composite_scores.tsv"), sep = "\t")
fwrite(st$tests, file.path(data_dir, "block03_HCC_vs_control_by_celltype_tests.tsv"), sep = "\t")

primary_cells <- dt[!is.na(disease_group)]
cell_level_tests <- primary_cells[, {
  wt <- wilcox.test(Scoring ~ disease_group)
  .(
    n_control_cells = sum(disease_group == "Control", na.rm = TRUE),
    n_hcc_cells = sum(disease_group == "HCC", na.rm = TRUE),
    mean_control = mean(Scoring[disease_group == "Control"], na.rm = TRUE),
    mean_hcc = mean(Scoring[disease_group == "HCC"], na.rm = TRUE),
    delta_hcc_control = mean(Scoring[disease_group == "HCC"], na.rm = TRUE) - mean(Scoring[disease_group == "Control"], na.rm = TRUE),
    p_value = wt$p.value
  )
}, by = celltype]
cell_level_tests[, p_adj_BH := p.adjust(p_value, method = "BH")]
fwrite(cell_level_tests, file.path(data_dir, "block03_cell_level_HCC_vs_control_by_celltype_tests.tsv"), sep = "\t")

overall_sample <- dt[!is.na(disease_group), .(sample_mean = mean(Scoring, na.rm = TRUE), n_cells = .N), by = .(sample, patient, disease_group, site)]
overall_test <- wilcox.test(sample_mean ~ disease_group, data = overall_sample)
overall_dt <- data.table(
  group_1 = "Control",
  group_2 = "HCC",
  n_control_samples = sum(overall_sample$disease_group == "Control"),
  n_hcc_samples = sum(overall_sample$disease_group == "HCC"),
  mean_control = mean(overall_sample$sample_mean[overall_sample$disease_group == "Control"], na.rm = TRUE),
  mean_hcc = mean(overall_sample$sample_mean[overall_sample$disease_group == "HCC"], na.rm = TRUE),
  delta_hcc_control = mean(overall_sample$sample_mean[overall_sample$disease_group == "HCC"], na.rm = TRUE) - mean(overall_sample$sample_mean[overall_sample$disease_group == "Control"], na.rm = TRUE),
  p_value = overall_test$p.value
)
fwrite(overall_dt, file.path(data_dir, "block03_HCC_vs_control_overall_test.tsv"), sep = "\t")

prop <- dt[!is.na(disease_group), .N, by = .(disease_group, celltype)]
prop[, total := sum(N), by = disease_group]
prop[, fraction := N / total]
prop_wide <- dcast(prop, celltype ~ disease_group, value.var = "fraction", fill = 0)
prop_wide[, prop_delta_hcc_control := HCC - Control]

block2 <- fread(block2_tests_path)
block2 <- block2[celltype != "ALL", .(
  celltype,
  trs_delta_hcc_control = mean_group_2 - mean_group_1,
  trs_p_adj_BH = p_adj_BH
)]

block3 <- cell_level_tests[, .(
  celltype,
  mech_delta_hcc_control = delta_hcc_control,
  mech_p_adj_BH = p_adj_BH
)]
mean_rank <- celltype_summary[, .(celltype, mean_scoring)]

evidence <- Reduce(function(x, y) merge(x, y, by = "celltype", all = TRUE), list(prop_wide, block2, block3, mean_rank))
evidence[, prop_rank := frank(-prop_delta_hcc_control, ties.method = "average")]
evidence[, trs_rank := frank(-trs_delta_hcc_control, ties.method = "average")]
evidence[, mech_rank := frank(-mean_scoring, ties.method = "average")]
evidence[, eligible_key_cell := prop_delta_hcc_control > 0 & trs_delta_hcc_control > 0 & trs_p_adj_BH < 0.05 & mech_delta_hcc_control > 0 & mech_p_adj_BH < 0.05]
evidence[, integrated_rank_score := prop_rank + trs_rank + mech_rank]
setorder(evidence, -eligible_key_cell, -mean_scoring, integrated_rank_score, -mech_delta_hcc_control)
evidence[, key_cell_candidate := FALSE]
if (nrow(evidence) > 0) evidence[1, key_cell_candidate := TRUE]
key_cell <- evidence[key_cell_candidate == TRUE, celltype][1]
fwrite(evidence, file.path(data_dir, "block03_key_cell_evidence_table.tsv"), sep = "\t")
writeLines(key_cell, file.path(data_dir, "block03_key_cell_candidate.txt"))

p_umap_score <- ggplot(dt, aes(UMAP_1, UMAP_2, color = Scoring)) +
  geom_point(size = 0.08, alpha = 0.8) +
  scale_color_viridis_c(option = "magma") +
  coord_equal() +
  theme_classic(base_size = 11) +
  labs(title = "Composite mechanical activity", color = "Scoring", x = "UMAP 1", y = "UMAP 2")

p_umap_celltype <- ggplot(dt, aes(UMAP_1, UMAP_2, color = celltype)) +
  geom_point(size = 0.08, alpha = 0.75) +
  coord_equal() +
  theme_classic(base_size = 11) +
  guides(color = guide_legend(override.aes = list(size = 2))) +
  labs(title = "Annotated cell types", x = "UMAP 1", y = "UMAP 2")

key_col <- "#E85C4A"
nonkey_col <- "#E7C93B"
celltype_order <- celltype_summary[order(-mean_scoring), celltype]
dt[, celltype_plot := factor(celltype, levels = celltype_order)]

method_plot <- copy(method_summary)
method_plot[, celltype := factor(celltype, levels = rev(celltype_order))]
method_plot[, method := factor(method, levels = c("AUCell", "UCell", "singscore", "ssGSEA", "AddModuleScore", "Scoring"))]
method_plot[, is_key := as.character(celltype) == key_cell]

p_method <- ggplot(method_plot, aes(method, celltype)) +
  geom_point(aes(size = pmin(99.9, pmax(0, scales::rescale(abs(mean_score), to = c(40, 99.9)))),
                 color = mean_score), alpha = 0.92) +
  geom_rect(
    data = unique(method_plot[is_key == TRUE, .(celltype)]),
    aes(xmin = 0.5, xmax = 6.5, ymin = as.numeric(celltype) - 0.48, ymax = as.numeric(celltype) + 0.48),
    inherit.aes = FALSE, fill = NA, color = key_col, linewidth = 0.6
  ) +
  scale_color_gradient2(low = "#2B8CBE", mid = "#F7F7F7", high = "#D7301F", midpoint = 0, name = "Average\nscore") +
  scale_size(range = c(2.1, 6.2), name = "Relative\nsignal") +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(color = "black")) +
  labs(title = "Five-algorithm mechanical activity", x = NULL, y = NULL)

p_celltype <- ggplot(dt, aes(celltype_plot, Scoring, fill = celltype_plot)) +
  geom_violin(width = 0.68, scale = "width", linewidth = 0.2, color = "#222222", show.legend = FALSE, trim = TRUE) +
  geom_boxplot(width = 0.09, outlier.size = 0.05, linewidth = 0.18, fill = "white", color = "#222222", show.legend = FALSE) +
  scale_fill_manual(values = setNames(ifelse(celltype_order == key_cell, key_col, nonkey_col), celltype_order)) +
  geom_hline(yintercept = median(dt$Scoring, na.rm = TRUE), linetype = "dashed", color = "#B85C5C", linewidth = 0.35) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1)) +
  labs(title = "Mechanical Scoring across cell types", x = NULL, y = "Scoring")

overall_y <- max(overall_sample$sample_mean, na.rm = TRUE)
overall_span <- diff(range(overall_sample$sample_mean, na.rm = TRUE))
p_group <- ggplot(overall_sample, aes(disease_group, sample_mean, fill = disease_group)) +
  geom_boxplot(width = 0.28, outlier.shape = NA, linewidth = 0.22, color = "#333333", alpha = 0.58, show.legend = FALSE) +
  geom_point(position = position_jitter(width = 0.04, height = 0), size = 1.05, shape = 21, stroke = 0.22, color = "#333333", alpha = 0.78, show.legend = FALSE) +
  scale_fill_manual(values = c(Control = "#9BB9E2", HCC = "#F2B77F"), labels = c("Normal", "Tumor")) +
  annotate("segment", x = 1, xend = 2, y = overall_y + overall_span * 0.16, yend = overall_y + overall_span * 0.16, linewidth = 0.24) +
  annotate("segment", x = 1, xend = 1, y = overall_y + overall_span * 0.12, yend = overall_y + overall_span * 0.16, linewidth = 0.24) +
  annotate("segment", x = 2, xend = 2, y = overall_y + overall_span * 0.12, yend = overall_y + overall_span * 0.16, linewidth = 0.24) +
  annotate("text", x = 1.5, y = overall_y + overall_span * 0.22, label = p_to_stars(overall_test$p.value), fontface = "bold", size = 3.2) +
  coord_cartesian(ylim = c(min(overall_sample$sample_mean, na.rm = TRUE), overall_y + overall_span * 0.30)) +
  theme_classic(base_size = 11) +
  theme(panel.grid.major.y = element_line(color = "#ECECEC", linewidth = 0.22),
        panel.grid.major.x = element_blank(),
        axis.text.x = element_text(angle = 35, hjust = 1)) +
  labs(title = "Sample-level mechanical Scoring", x = NULL, y = "Sample mean Scoring")

st$sample_level[, celltype := factor(celltype, levels = celltype_order)]
st$tests[, celltype := factor(celltype, levels = celltype_order)]
sample_level_primary <- st$sample_level[!is.na(disease_group)]
st$tests[, sig_label := fifelse(
  is.na(p_adj_BH), "NA",
  fifelse(p_adj_BH < 0.001, "***", fifelse(p_adj_BH < 0.01, "**", fifelse(p_adj_BH < 0.05, "*", "ns")))
)]
st$tests[, label := paste0("FDR=", signif(p_adj_BH, 2), " ", sig_label)]
ann_y <- sample_level_primary[, .(y = max(sample_mean, na.rm = TRUE)), by = celltype]
ann_y[, y := y + 0.08 * diff(range(sample_level_primary$sample_mean, na.rm = TRUE))]
ann_y <- merge(st$tests, ann_y, by = "celltype", all.x = TRUE)

bracket_dt <- merge(
  st$tests[, .(celltype, sig_label)],
  sample_level_primary[, .(y = max(sample_mean, na.rm = TRUE), span = diff(range(sample_mean, na.rm = TRUE))), by = celltype],
  by = "celltype",
  all.x = TRUE
)
bracket_dt[!is.finite(span) | span == 0, span := 0.2]
bracket_dt[, `:=`(
  x = as.numeric(celltype),
  y0 = y + span * 0.10,
  y1 = y + span * 0.18,
  y_text = y + span * 0.26
)]

p_celltype_compare <- ggplot(sample_level_primary, aes(celltype, sample_mean, fill = disease_group)) +
  geom_boxplot(position = position_dodge(width = 0.56), width = 0.22, outlier.shape = NA, linewidth = 0.20, color = "#333333", alpha = 0.58) +
  geom_point(aes(group = disease_group), position = position_jitterdodge(jitter.width = 0.025, dodge.width = 0.56), size = 0.72, shape = 21, stroke = 0.18, color = "#333333", alpha = 0.72, show.legend = FALSE) +
  geom_segment(data = bracket_dt, aes(x = x - 0.16, xend = x + 0.16, y = y1, yend = y1), inherit.aes = FALSE, linewidth = 0.22) +
  geom_segment(data = bracket_dt, aes(x = x - 0.16, xend = x - 0.16, y = y0, yend = y1), inherit.aes = FALSE, linewidth = 0.22) +
  geom_segment(data = bracket_dt, aes(x = x + 0.16, xend = x + 0.16, y = y0, yend = y1), inherit.aes = FALSE, linewidth = 0.22) +
  geom_text(data = bracket_dt, aes(x = x, y = y_text, label = sig_label), inherit.aes = FALSE, size = 2.6, fontface = "bold") +
  scale_fill_manual(values = c(Control = "#9BB9E2", HCC = "#F2B77F"), labels = c("Normal", "Tumor")) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        panel.grid.major.y = element_line(color = "#ECECEC", linewidth = 0.22),
        panel.grid.major.x = element_blank(),
        legend.position = "top") +
  labs(
    title = "Tumor vs normal mechanical Scoring by cell type",
    x = NULL,
    y = "Sample mean composite Scoring",
    fill = "Tissue"
  )

p_evidence <- evidence[, .(celltype, prop_delta_hcc_control, trs_delta_hcc_control, mech_delta_hcc_control)]
evidence_long <- melt(p_evidence, id.vars = "celltype", variable.name = "evidence", value.name = "value")
p_key <- ggplot(evidence_long, aes(value, reorder(celltype, value), fill = evidence)) +
  geom_col(position = "dodge") +
  theme_classic(base_size = 10) +
  labs(title = paste("Key cell nomination:", key_cell), x = "HCC-Control evidence", y = NULL, fill = NULL)

save_plot_pair(p_umap_score, "Block03_panel_A_composite_scoring_UMAP", width = 7, height = 6)
save_plot_pair(p_umap_celltype, "Block03_panel_B_UMAP_celltype", width = 7, height = 6)
save_plot_pair(p_group, "Block03_panel_C_sample_level_Tumor_vs_Normal", width = 6, height = 5.5)
save_plot_pair(p_celltype, "Block03_panel_D_mechanical_activity_by_celltype", width = 7, height = 5.8)
save_plot_pair(p_celltype_compare, "Block03_panel_E_celltype_Tumor_vs_Normal_scoring", width = 10.5, height = 5.8)
save_plot_pair(p_method, "Block03_panel_F_five_algorithm_activity_landscape", width = 7.5, height = 5.5)
save_plot_pair(p_key, "Block03_panel_G_key_cell_nomination_evidence", width = 8, height = 5.5)

panel <- (p_umap_score | p_umap_celltype | p_group) / (p_celltype | p_celltype_compare) / (p_method | p_key) +
  plot_annotation(
    title = "Block 03. Five-algorithm mechanical activity scoring",
    subtitle = "AUCell, UCell, singscore, GSVA/ssGSEA and Seurat AddModuleScore; includes required cell-type HCC vs Control comparison",
    tag_levels = "A"
  ) &
  theme(plot.tag = element_text(face = "bold", size = 14))

ggsave(file.path(fig_dir, "Block03_multi_algorithm_mechanical_activity_master_figure.png"), panel, width = 18, height = 15, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "Block03_multi_algorithm_mechanical_activity_master_figure.pdf"), panel, width = 18, height = 15, bg = "white")

sink(file.path(out_dir, "summary.txt"))
cat("block\t03_multi_algorithm_mechanical_activity\n")
cat("required_method\tAUCell,UCell,singscore,GSVA_ssGSEA,AddModuleScore plus standardized composite Scoring\n")
cat("status\tcompleted\n")
cat("block01_seurat_object\t", block01_rds, "\n", sep = "")
cat("mechanical_gene_panel\t", mrg_path, "\n", sep = "")
cat("mechanical_genes_in_panel\t", length(mrg_genes), "\n", sep = "")
cat("mechanical_genes_overlap_scRNA\t", length(genes), "\n", sep = "")
cat("cells_scored\t", nrow(dt), "\n", sep = "")
cat("hcc_vs_control_definition\tTumor=HCC; Normal=Control; PVTT/Lymph excluded from primary HCC-control tests\n")
cat("key_cell_selection_basis\tBlock1 Tumor-vs-Normal cell proportion increase, Block2 TRS Tumor-vs-Normal increase/significance, and Block3 cell-level mechanical Scoring Tumor-vs-Normal increase/significance; sample-level tests retained as robustness output\n")
cat("key_cell_candidate\t", key_cell, "\n", sep = "")
cat("master_figure\t", file.path(fig_dir, "Block03_multi_algorithm_mechanical_activity_master_figure.png"), "\n", sep = "")
cat("individual_panels\tfigures/Block03_panel_A_composite_scoring_UMAP.png; figures/Block03_panel_B_UMAP_celltype.png; figures/Block03_panel_C_sample_level_Tumor_vs_Normal.png; figures/Block03_panel_D_mechanical_activity_by_celltype.png; figures/Block03_panel_E_celltype_Tumor_vs_Normal_scoring.png; figures/Block03_panel_F_five_algorithm_activity_landscape.png; figures/Block03_panel_G_key_cell_nomination_evidence.png\n")
sink()

writeLines(c(
  "# Block 03: Multi-algorithm Mechanical Activity",
  "",
  "This block follows the Block 3 analysis specification using the real R packages AUCell, UCell, singscore, GSVA/ssGSEA and Seurat AddModuleScore.",
  "",
  "Outputs:",
  "- data/block03_mechanical_activity_scores_per_cell.tsv.gz",
  "- data/block03_cell_level_HCC_vs_control_by_celltype_tests.tsv",
  "- data/block03_HCC_vs_control_by_celltype_tests.tsv",
  "- data/block03_key_cell_evidence_table.tsv",
  "- data/block03_key_cell_candidate.txt",
  "- figures/Block03_multi_algorithm_mechanical_activity_master_figure.png",
  "- figures/Block03_panel_A_composite_scoring_UMAP.png",
  "- figures/Block03_panel_B_UMAP_celltype.png",
  "- figures/Block03_panel_C_sample_level_Tumor_vs_Normal.png",
  "- figures/Block03_panel_D_mechanical_activity_by_celltype.png",
  "- figures/Block03_panel_E_celltype_Tumor_vs_Normal_scoring.png",
  "- figures/Block03_panel_F_five_algorithm_activity_landscape.png",
  "- figures/Block03_panel_G_key_cell_nomination_evidence.png",
  "",
  "Primary HCC-control comparisons use Tumor = HCC and Normal = Control; PVTT/Lymph are excluded from primary tests.",
  "Key-cell selection uses the the specified cell-level mechanical-score comparison, with sample-level tests retained as robustness output.",
  "",
  paste0("Current key-cell candidate: ", key_cell)
), file.path(out_dir, "README.md"))

message("Block03 complete. Key-cell candidate: ", key_cell)
