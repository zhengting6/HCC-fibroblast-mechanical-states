#!/usr/bin/env Rscript
# Block02: formal scPagwas/TRS analysis for the analysis specification.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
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

scp_lib <- Sys.getenv("LIHC_BLOCK02_R_LIBS", "")
if (nzchar(scp_lib) && dir.exists(scp_lib)) .libPaths(c(scp_lib, .libPaths()))

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(scPagwas)
})

out_dir <- file.path(proj_dir, "results/block02_single_cell_trs_like_scoring")
data_dir <- file.path(out_dir, "data")
fig_dir <- file.path(out_dir, "figures")
run_root <- file.path(out_dir, "results")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(run_root, recursive = TRUE, showWarnings = FALSE)

block01_rds <- file.path(proj_dir, "results/block01_scrna_processing_annotation/data/block01_seurat_object.rds")
gwas_summary <- Sys.getenv(
  "SCPAGWAS_GWAS_SUMMARY",
  file.path(proj_dir, "data/gwas/ieu-b-4953_scPagwas_summary_LP2.tsv.gz")
)
full_gwas_summary <- file.path(proj_dir, "data/gwas/ieu-b-4953.scpagwas.tsv.gz")
vcf_file <- file.path(proj_dir, "data/gwas/ieu-b-4953.vcf.gz")
converter <- file.path(out_dir, "code/prepare_ieu_b_4953_scpagwas.py")
cell_score_out <- file.path(data_dir, "block02_scpagwas_cell_scores.tsv.gz")
gene_pcc_out <- file.path(data_dir, "block02_scpagwas_gene_PCC.tsv")
seurat_out <- file.path(data_dir, "block02_seurat_with_scpagwas_scores.rds")

save_plot_pair <- function(plot, basename, width, height, dpi = 300) {
  ggsave(file.path(fig_dir, paste0(basename, ".pdf")), plot, width = width, height = height, dpi = dpi, bg = "white")
  ggsave(file.path(fig_dir, paste0(basename, ".png")), plot, width = width, height = height, dpi = dpi, bg = "white")
}

format_p_label <- function(p) {
  if (is.na(p)) return("p = NA")
  if (p < 0.001) return("p < 0.001")
  sprintf("p = %.3f", p)
}

p_to_stars <- function(p) {
  if (is.na(p)) return("ns")
  if (p < 1e-4) return("****")
  if (p < 1e-3) return("***")
  if (p < 1e-2) return("**")
  if (p < 5e-2) return("*")
  "ns"
}

patch_scpagwas_single_data_input <- function() {
  patched <- function(Pagwas, Single_data, nfeatures = NULL, Pathway_list = NULL, assay = "RNA", min_clustercells = 5) {
    if (!("Seurat" %in% class(Single_data))) return(Pagwas)
    celltype_anno <- data.frame(
      cellnames = rownames(Single_data@meta.data),
      annotation = as.vector(SeuratObject::Idents(Single_data))
    )
    rownames(celltype_anno) <- celltype_anno$cellnames
    kept <- names(which(table(celltype_anno$annotation) > min_clustercells))
    celltype_anno <- celltype_anno[celltype_anno$annotation %in% kept, ]
    Single_data <- Single_data[, celltype_anno$cellnames]
    Pagwas$Celltype_anno <- celltype_anno
    Pagwas$data_mat <- tryCatch(
      SeuratObject::GetAssayData(Single_data, layer = "data", assay = assay),
      error = function(e) SeuratObject::GetAssayData(Single_data, slot = "data", assay = assay)
    )
    merge_scexpr <- Seurat::AggregateExpression(Single_data, assays = assay)[[assay]]
    Pagwas$VariableFeatures <- rownames(Pagwas$data_mat)
    pagene <- intersect(unique(unlist(Pathway_list)), rownames(Pagwas$data_mat))
    if (length(pagene) < 100) stop("Too few overlapping pathway genes.", call. = FALSE)
    Pagwas$VariableFeatures <- intersect(Pagwas$VariableFeatures, pagene)
    Pagwas$merge_scexpr <- merge_scexpr[Pagwas$VariableFeatures, , drop = FALSE]
    Pagwas
  }
  assignInNamespace("Single_data_input", patched, ns = "scPagwas")
}

read_gwas <- function(path) {
  gwas <- fread(cmd = paste("gzip -dc", shQuote(path)))
  needed <- c("chrom", "pos", "rsid", "se", "beta", "maf")
  miss <- setdiff(needed, names(gwas))
  if (length(miss) > 0) stop("GWAS summary missing columns: ", paste(miss, collapse = ","), call. = FALSE)
  gwas <- gwas[, ..needed]
  gwas[, `:=`(pos = as.numeric(pos), se = as.numeric(se), beta = as.numeric(beta), maf = as.numeric(maf))]
  unique(gwas[is.finite(pos) & is.finite(se) & is.finite(beta) & is.finite(maf) & se > 0], by = "rsid")
}

prepare_memory_safe_gwas <- function() {
  if (!file.exists(full_gwas_summary)) {
    if (!file.exists(vcf_file)) stop("Missing full ieu-b-4953 VCF: ", vcf_file, call. = FALSE)
    py_candidates <- c(Sys.getenv("LIHC_PYTHON", ""), file.path(proj_dir, "graphban_env/bin/python"), Sys.which("python3"), Sys.which("python"))
    py <- ""
    for (candidate in py_candidates[nzchar(py_candidates)]) {
      if (file.exists(candidate)) {
        py <- candidate
        break
      }
    }
    if (!nzchar(py)) stop("Cannot find Python to convert ieu-b-4953 VCF.", call. = FALSE)
    status <- system2(py, c(converter, "--vcf", vcf_file, "--out", full_gwas_summary))
    if (!identical(status, 0L)) stop("Failed to convert ieu-b-4953 VCF into scPagwas format.", call. = FALSE)
  }
  if (!file.exists(gwas_summary)) {
    message("Creating memory-safe LP>=2 GWAS subset for scPagwas.")
    cmd <- sprintf(
      "gzip -dc %s | awk 'BEGIN{FS=OFS=\"\\t\"} NR==1{print \"chrom\",\"pos\",\"rsid\",\"se\",\"beta\",\"maf\"; next} $8 >= 2 {print $1,$2,$3,$5,$4,$6}' | gzip -c > %s",
      shQuote(full_gwas_summary),
      shQuote(gwas_summary)
    )
    status <- system(cmd)
    if (!identical(status, 0L)) stop("Failed to create LP>=2 scPagwas GWAS subset.", call. = FALSE)
  }
}

postprocess_scores <- function(cell_scores) {
  cell_scores[, hcc_control_group := fifelse(site == "Normal", "Control",
                                             fifelse(site == "Tumor", "HCC", NA_character_))]
  cell_scores[, extended_site_group := fifelse(site == "Normal", "Control",
                                               fifelse(site %in% c("Tumor", "PVTT", "Lymph"), "HCC_related", NA_character_))]
  cell_scores[, hcc_control_group := factor(hcc_control_group, levels = c("Control", "HCC"))]
  cell_scores[, extended_site_group := factor(extended_site_group, levels = c("Control", "HCC_related"))]
  cell_scores[, disease_group := hcc_control_group]
  fwrite(cell_scores, cell_score_out, sep = "\t")

  by_celltype <- cell_scores[, .(
    n_cells = .N,
    trs_mean = mean(scPagwas_TRS, na.rm = TRUE),
    trs_median = median(scPagwas_TRS, na.rm = TRUE),
    trs_q1 = quantile(scPagwas_TRS, 0.25, na.rm = TRUE),
    trs_q3 = quantile(scPagwas_TRS, 0.75, na.rm = TRUE)
  ), by = celltype][order(-trs_mean)]
  fwrite(by_celltype, file.path(data_dir, "block02_scpagwas_celltype_summary.tsv"), sep = "\t")

  by_site_celltype <- cell_scores[, .(
    n_cells = .N,
    trs_mean = mean(scPagwas_TRS, na.rm = TRUE),
    trs_median = median(scPagwas_TRS, na.rm = TRUE)
  ), by = .(disease_group, site, celltype)][order(disease_group, site, -trs_mean)]
  fwrite(by_site_celltype, file.path(data_dir, "block02_scpagwas_site_celltype_summary.tsv"), sep = "\t")

  primary_scores <- cell_scores[!is.na(hcc_control_group)]
  tests <- primary_scores[, {
    wt <- wilcox.test(scPagwas_TRS ~ hcc_control_group)
    .(group_1 = "Control", group_2 = "HCC",
      comparison_scope = "Tumor_vs_Normal_cells",
      n_group_1 = sum(hcc_control_group == "Control", na.rm = TRUE),
      n_group_2 = sum(hcc_control_group == "HCC", na.rm = TRUE),
      mean_group_1 = mean(scPagwas_TRS[hcc_control_group == "Control"], na.rm = TRUE),
      mean_group_2 = mean(scPagwas_TRS[hcc_control_group == "HCC"], na.rm = TRUE),
      p_value = wt$p.value)
  }, by = celltype]
  overall <- primary_scores[, {
    wt <- wilcox.test(scPagwas_TRS ~ hcc_control_group)
    .(celltype = "ALL", group_1 = "Control", group_2 = "HCC",
      comparison_scope = "Tumor_vs_Normal_cells",
      n_group_1 = sum(hcc_control_group == "Control", na.rm = TRUE),
      n_group_2 = sum(hcc_control_group == "HCC", na.rm = TRUE),
      mean_group_1 = mean(scPagwas_TRS[hcc_control_group == "Control"], na.rm = TRUE),
      mean_group_2 = mean(scPagwas_TRS[hcc_control_group == "HCC"], na.rm = TRUE),
      p_value = wt$p.value)
  }]
  tests <- rbind(overall, tests, fill = TRUE)
  tests[, p_adj_BH := p.adjust(p_value, method = "BH")]
  fwrite(tests, file.path(data_dir, "block02_scpagwas_HCC_vs_control_tests.tsv"), sep = "\t")

  sample_summary <- cell_scores[, .(
    n_cells = .N,
    trs_mean = mean(scPagwas_TRS, na.rm = TRUE),
    trs_median = median(scPagwas_TRS, na.rm = TRUE)
  ), by = .(sample, site, hcc_control_group)][order(site, sample)]
  fwrite(sample_summary, file.path(data_dir, "block02_scpagwas_sample_level_summary.tsv"), sep = "\t")

  sample_celltype_summary <- cell_scores[, .(
    n_cells = .N,
    trs_mean = mean(scPagwas_TRS, na.rm = TRUE),
    trs_median = median(scPagwas_TRS, na.rm = TRUE)
  ), by = .(sample, site, hcc_control_group, celltype)][order(site, sample, celltype)]
  fwrite(sample_celltype_summary, file.path(data_dir, "block02_scpagwas_sample_celltype_summary.tsv"), sep = "\t")

  sample_primary <- sample_summary[!is.na(hcc_control_group)]
  sample_tests <- sample_primary[, {
    wt <- wilcox.test(trs_mean ~ hcc_control_group, exact = FALSE)
    .(celltype = "ALL", group_1 = "Control", group_2 = "HCC",
      comparison_scope = "Tumor_vs_Normal_sample_means",
      n_group_1 = sum(hcc_control_group == "Control", na.rm = TRUE),
      n_group_2 = sum(hcc_control_group == "HCC", na.rm = TRUE),
      mean_group_1 = mean(trs_mean[hcc_control_group == "Control"], na.rm = TRUE),
      mean_group_2 = mean(trs_mean[hcc_control_group == "HCC"], na.rm = TRUE),
      p_value = wt$p.value)
  }]
  sample_celltype_primary <- sample_celltype_summary[!is.na(hcc_control_group)]
  sample_celltype_tests <- sample_celltype_primary[, {
    if (length(unique(hcc_control_group)) < 2) {
      .(group_1 = "Control", group_2 = "HCC",
        comparison_scope = "Tumor_vs_Normal_sample_means",
        n_group_1 = sum(hcc_control_group == "Control", na.rm = TRUE),
        n_group_2 = sum(hcc_control_group == "HCC", na.rm = TRUE),
        mean_group_1 = mean(trs_mean[hcc_control_group == "Control"], na.rm = TRUE),
        mean_group_2 = mean(trs_mean[hcc_control_group == "HCC"], na.rm = TRUE),
        p_value = NA_real_)
    } else {
      wt <- wilcox.test(trs_mean ~ hcc_control_group, exact = FALSE)
      .(group_1 = "Control", group_2 = "HCC",
        comparison_scope = "Tumor_vs_Normal_sample_means",
        n_group_1 = sum(hcc_control_group == "Control", na.rm = TRUE),
        n_group_2 = sum(hcc_control_group == "HCC", na.rm = TRUE),
        mean_group_1 = mean(trs_mean[hcc_control_group == "Control"], na.rm = TRUE),
        mean_group_2 = mean(trs_mean[hcc_control_group == "HCC"], na.rm = TRUE),
        p_value = wt$p.value)
    }
  }, by = celltype]
  sample_tests <- rbind(sample_tests, sample_celltype_tests, fill = TRUE)
  sample_tests[, p_adj_BH := p.adjust(p_value, method = "BH")]
  fwrite(sample_tests, file.path(data_dir, "block02_scpagwas_sample_level_celltype_tests.tsv"), sep = "\t")

  ref_status <- cell_scores[!is.na(hcc_control_group)]
  ref_status[, plot_group := factor(ifelse(hcc_control_group == "HCC", "Tumor", "Normal"), levels = c("Tumor", "Normal"))]
  group_cols <- c(Tumor = "#ef3b2c", Normal = "#42b7c7")
  celltype_cols <- c(
    `T/NK` = "#ef6a5b", Myeloid = "#1f9e89", Endothelial = "#26547c",
    Fibroblast = "#8dd3c7", Hepatocyte = "#80b1d3", B = "#bebada"
  )
  score_cols <- c("#d9d9d9", "#c7b8ae", "#a6611a", "#7f0000")
  overall_p <- tests[celltype == "ALL", p_value][1]
  sample_p_adj <- sample_tests[celltype == "ALL", p_adj_BH][1]
  celltype_p <- kruskal.test(scPagwas_TRS ~ celltype, data = cell_scores)$p.value

  sample_celltype_label_dt <- copy(sample_tests[celltype != "ALL", .(celltype, p_adj_BH)])
  sample_celltype_label_dt[, label := vapply(p_adj_BH, p_to_stars, character(1))]
  sample_celltype_y <- sample_celltype_primary[, .(y = max(trs_mean, na.rm = TRUE) + 0.055), by = celltype]
  sample_celltype_label_dt <- merge(sample_celltype_label_dt, sample_celltype_y, by = "celltype", all.x = TRUE)

  p_group_umap <- ggplot(ref_status, aes(UMAP_1, UMAP_2, color = plot_group)) +
    geom_point(size = 0.18, alpha = 0.9) +
    scale_color_manual(values = group_cols, name = NULL) +
    coord_equal() +
    theme_classic(base_size = 11) +
    guides(color = guide_legend(override.aes = list(size = 3.2, alpha = 1))) +
    theme(legend.position = c(0.18, 0.88), legend.background = element_blank()) +
    labs(x = "UMAP_1", y = "UMAP_2", title = "GSE149614")

  p_score_umap <- ggplot(cell_scores, aes(UMAP_1, UMAP_2)) +
    geom_point(color = "#d0d0d0", size = 0.12, alpha = 0.65) +
    geom_point(aes(color = scPagwas_TRS), size = 0.16, alpha = 0.85) +
    scale_color_gradientn(colors = score_cols, name = "TRS") +
    coord_equal() +
    theme_classic(base_size = 11) +
    labs(x = "UMAP_1", y = "UMAP_2", title = "scPagwas HCC TRS")

  y_top <- max(primary_scores$scPagwas_TRS, na.rm = TRUE)
  y_bracket <- y_top + 0.08
  point_dt <- primary_scores[, .SD[sample.int(.N, min(.N, 900))], by = hcc_control_group]

  p_overall_violin <- ggplot(primary_scores, aes(hcc_control_group, scPagwas_TRS, fill = hcc_control_group)) +
    geom_violin(width = 0.46, trim = TRUE, linewidth = 0.28, color = "#2f2f2f", alpha = 0.92, show.legend = FALSE) +
    geom_boxplot(width = 0.105, outlier.shape = NA, linewidth = 0.28, fill = "white", color = "#202020", alpha = 0.72, show.legend = FALSE) +
    geom_point(
      data = point_dt,
      aes(color = hcc_control_group),
      position = position_jitter(width = 0.055, height = 0),
      size = 0.22, alpha = 0.13, show.legend = FALSE
    ) +
    scale_fill_manual(values = c(Control = group_cols[["Normal"]], HCC = group_cols[["Tumor"]])) +
    scale_color_manual(values = c(Control = group_cols[["Normal"]], HCC = group_cols[["Tumor"]])) +
    annotate("segment", x = 1, xend = 2, y = y_bracket, yend = y_bracket, linewidth = 0.3) +
    annotate("segment", x = 1, xend = 1, y = y_bracket - 0.025, yend = y_bracket, linewidth = 0.3) +
    annotate("segment", x = 2, xend = 2, y = y_bracket - 0.025, yend = y_bracket, linewidth = 0.3) +
    annotate("text", x = 1.5, y = y_bracket + 0.025, label = p_to_stars(overall_p), size = 4.2, fontface = "bold") +
    coord_cartesian(ylim = c(min(primary_scores$scPagwas_TRS, na.rm = TRUE), y_bracket + 0.08)) +
    theme_classic(base_size = 11) +
    labs(x = NULL, y = "Scoring", title = "scPagwas HCC TRS")

  p_celltype_umap <- ggplot(cell_scores, aes(UMAP_1, UMAP_2, color = celltype)) +
    geom_point(size = 0.18, alpha = 0.9) +
    scale_color_manual(values = celltype_cols, name = "Cell type") +
    coord_equal() +
    theme_classic(base_size = 11) +
    guides(color = guide_legend(override.aes = list(size = 3.4, alpha = 1))) +
    theme(legend.position = "right") +
    labs(x = "UMAP_1", y = "UMAP_2", title = "Cell type")

  p_celltype_violin <- ggplot(cell_scores, aes(celltype, scPagwas_TRS, fill = celltype)) +
    geom_violin(width = 0.9, trim = TRUE, linewidth = 0.25, color = "#333333", show.legend = FALSE) +
    geom_boxplot(width = 0.1, outlier.shape = NA, linewidth = 0.2, alpha = 0.3, show.legend = FALSE) +
    scale_fill_manual(values = celltype_cols) +
    theme_classic(base_size = 11) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1)) +
    labs(x = NULL, y = "Scoring", title = NULL)

  p_sample_celltype <- ggplot(sample_celltype_primary, aes(celltype, trs_mean, fill = hcc_control_group)) +
    geom_boxplot(
      position = position_dodge(width = 0.72), width = 0.55,
      outlier.shape = NA, linewidth = 0.28, color = "#333333", alpha = 0.85
    ) +
    geom_point(
      aes(group = hcc_control_group),
      position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.72),
      size = 1.9, shape = 21, color = "#202020", stroke = 0.18, alpha = 0.92
    ) +
    scale_fill_manual(values = c(Control = group_cols[["Normal"]], HCC = group_cols[["Tumor"]]), labels = c("Normal", "Tumor"), name = "Tissue") +
    geom_text(data = sample_celltype_label_dt, aes(x = celltype, y = y, label = label), inherit.aes = FALSE, size = 3.1) +
    theme_classic(base_size = 11) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "top") +
    labs(x = NULL, y = "Mean TRS per sample", title = "Sample-level TRS by cell type")

  sample_y_top <- max(sample_primary$trs_mean, na.rm = TRUE)
  sample_y_bottom <- min(sample_primary$trs_mean, na.rm = TRUE)
  sample_bracket <- sample_y_top + 0.035
  p_sample <- ggplot(sample_primary, aes(hcc_control_group, trs_mean, fill = hcc_control_group)) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.42, linewidth = 0.35, color = "#222222", show.legend = FALSE) +
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.12, linewidth = 0.35, color = "#222222", show.legend = FALSE) +
    geom_point(position = position_jitter(width = 0.08), size = 2.4, shape = 21, color = "#202020", alpha = 0.9, show.legend = FALSE) +
    scale_fill_manual(values = c(Control = group_cols[["Normal"]], HCC = group_cols[["Tumor"]])) +
    annotate("segment", x = 1, xend = 2, y = sample_bracket, yend = sample_bracket, linewidth = 0.3) +
    annotate("segment", x = 1, xend = 1, y = sample_bracket - 0.018, yend = sample_bracket, linewidth = 0.3) +
    annotate("segment", x = 2, xend = 2, y = sample_bracket - 0.018, yend = sample_bracket, linewidth = 0.3) +
    annotate("text", x = 1.5, y = sample_bracket + 0.02, label = p_to_stars(sample_p_adj), size = 4.2, fontface = "bold") +
    coord_cartesian(ylim = c(sample_y_bottom - 0.02, sample_bracket + 0.055)) +
    theme_classic(base_size = 11) +
    labs(title = "Sample-level TRS", x = NULL, y = "Mean scoring")

  p_heat <- ggplot(by_site_celltype, aes(site, celltype, fill = trs_mean)) +
    geom_point(aes(size = n_cells), shape = 21, color = "#2b2b2b", stroke = 0.22) +
    scale_fill_gradientn(colors = score_cols, name = "Mean TRS") +
    scale_size(range = c(2.5, 8), name = "Cells") +
    theme_classic(base_size = 11) +
    theme(panel.grid.major = element_line(color = "#eeeeee", linewidth = 0.35),
          panel.grid.minor = element_blank()) +
    labs(title = "Site x cell type TRS", x = NULL, y = NULL)
  shift_dt <- sample_tests[celltype != "ALL"]
  shift_dt[, mean_shift := mean_group_2 - mean_group_1]
  p_shift <- ggplot(shift_dt, aes(reorder(celltype, mean_shift), mean_shift)) +
    geom_col(fill = "#C44E52", width = 0.75) +
    coord_flip() + theme_classic(base_size = 12) +
    labs(title = "Sample-level TRS shift by cell type", x = NULL, y = "Mean difference")

  save_plot_pair(p_group_umap, "Block02_panel_A_UMAP_Tumor_Normal", width = 7, height = 6)
  save_plot_pair(p_score_umap, "Block02_panel_B_scPagwas_TRS_UMAP_score", width = 7, height = 6)
  save_plot_pair(p_overall_violin, "Block02_panel_C_scPagwas_TRS_Tumor_vs_Normal_violin_narrow", width = 5.4, height = 6)
  save_plot_pair(p_celltype_umap, "Block02_panel_D_UMAP_celltype", width = 7, height = 6)
  save_plot_pair(p_celltype_violin, "Block02_panel_E_scPagwas_TRS_by_celltype_violin", width = 7.5, height = 5.8)
  save_plot_pair(p_sample_celltype, "Block02_panel_F_scPagwas_TRS_celltype_Tumor_Normal_split_violin", width = 10, height = 5.8)
  save_plot_pair(p_sample, "Block02_panel_G_scPagwas_TRS_sample_level_dotplot", width = 5.4, height = 5.8)
  save_plot_pair(p_heat, "Block02_panel_H_site_celltype_TRS_dotplot", width = 7.5, height = 5.5)
  save_plot_pair(p_shift, "Block02_panel_I_celltype_Tumor_Normal_shift", width = 7, height = 5)

  master <- (p_group_umap | p_score_umap | p_overall_violin) /
    (p_celltype_umap | p_celltype_violin | p_sample_celltype) /
    (p_sample | p_heat | p_shift) +
    plot_annotation(
      title = "Block 02. scPagwas integration of GSE149614 scRNA and ieu-b-4953 HCC GWAS",
      subtitle = "Reference-style UMAP, score map, violin, and cell-type TRS comparisons",
      tag_levels = "A"
    ) &
    theme(plot.tag = element_text(face = "bold", size = 16))
  ggsave(file.path(fig_dir, "Block02_scPagwas_TRS_master_figure.png"), master, width = 18, height = 15, dpi = 300, bg = "white")
  ggsave(file.path(fig_dir, "Block02_scPagwas_TRS_master_figure.pdf"), master, width = 18, height = 15, dpi = 300, bg = "white")

  summary_dt <- data.table(
    metric = c("block", "required_method", "status", "strictness_note", "gwas_summary_path", "gwas_rows_used", "gwas_filter", "cells_used", "score_column", "primary_comparison", "site_supplement", "master_figure", "individual_panels"),
    value = c(
      "02_scPagwas_TRS",
      "Formal scPagwas integration of GSE149614 scRNA and HCC GWAS ieu-b-4953",
      "completed_with_memory_safe_PCC",
      "Not a full-all-SNP scPagwas run: full 6.3M SNP run exceeded the 24GB R vector limit; completed run uses LP>=2 GWAS subset and sparse PCC TRS derivation.",
      gwas_summary,
      nrow(read_gwas(gwas_summary)),
      "LP>=2 / p<=0.01; full 6.3M SNP run exceeded 24GB during scPagwas dense PCC/linking",
      nrow(cell_scores),
      "scPagwas.TRS.Score1 from sparse PCC top genes",
      "Tumor=HCC; Normal=Control; PVTT/Lymph excluded from primary HCC-control tests",
      "PVTT/Lymph retained only in site-level descriptive summaries/heatmap",
      file.path(fig_dir, "Block02_scPagwas_TRS_master_figure.png"),
      paste(
        "figures/Block02_panel_A_UMAP_Tumor_Normal.png",
        "figures/Block02_panel_B_scPagwas_TRS_UMAP_score.png",
        "figures/Block02_panel_C_scPagwas_TRS_Tumor_vs_Normal_violin_narrow.png",
        "figures/Block02_panel_D_UMAP_celltype.png",
        "figures/Block02_panel_E_scPagwas_TRS_by_celltype_violin.png",
        "figures/Block02_panel_F_scPagwas_TRS_celltype_Tumor_Normal_split_violin.png",
        "figures/Block02_panel_G_scPagwas_TRS_sample_level_dotplot.png",
        "figures/Block02_panel_H_site_celltype_TRS_dotplot.png",
        "figures/Block02_panel_I_celltype_Tumor_Normal_shift.png",
        sep = "; "
      )
    )
  )
  fwrite(summary_dt, file.path(data_dir, "block02_scpagwas_run_summary.tsv"), sep = "\t")
  sink(file.path(out_dir, "summary.txt"))
  for (i in seq_len(nrow(summary_dt))) cat(summary_dt$metric[i], "\t", summary_dt$value[i], "\n", sep = "")
  sink()
}

if (!file.exists(cell_score_out) || identical(Sys.getenv("SCPAGWAS_FORCE_RERUN"), "1")) {
  if (!file.exists(block01_rds)) stop("Missing Block01 Seurat object: ", block01_rds, call. = FALSE)
  prepare_memory_safe_gwas()
  if (!file.exists(gwas_summary)) stop("Missing GWAS summary: ", gwas_summary, call. = FALSE)

  gwas <- read_gwas(gwas_summary)
  so <- readRDS(block01_rds)
  DefaultAssay(so) <- "RNA"
  if (!"celltype" %in% colnames(so@meta.data)) stop("Block01 object lacks celltype metadata.", call. = FALSE)

  meta <- so@meta.data
  meta$Cell <- rownames(meta)
  counts <- tryCatch(
    SeuratObject::GetAssayData(so, assay = "RNA", layer = "counts"),
    error = function(e) SeuratObject::GetAssayData(so, assay = "RNA", slot = "counts")
  )
  umap <- Embeddings(so, reduction = "umap")[rownames(meta), , drop = FALSE]
  rm(so); gc()

  counts <- counts[, rownames(meta), drop = FALSE]
  keep_genes <- Matrix::rowSums(counts > 0) >= 3
  counts <- counts[keep_genes, , drop = FALSE]
  meta <- meta[colnames(counts), , drop = FALSE]
  umap <- umap[colnames(counts), , drop = FALSE]

  options(Seurat.object.assay.version = "v3")
  seu <- CreateSeuratObject(counts = counts, assay = "RNA", meta.data = meta, min.cells = 0, min.features = 0)
  seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  Idents(seu) <- seu$celltype

  run_dir_rel <- file.path("results/block02_single_cell_trs_like_scoring/results", paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_scpagwas_formal"))
  dir.create(file.path(proj_dir, run_dir_rel), recursive = TRUE, showWarnings = FALSE)
  patch_scpagwas_single_data_input()
  invisible(scPagwas_main(
    Pagwas = NULL, gwas_data = as.data.frame(gwas), output.prefix = "ieu-b-4953", output.dirs = run_dir_rel,
    block_annotation = block_annotation, Single_data = seu, assay = "RNA",
    Pathway_list = Genes_by_pathway_kegg, chrom_ld = chrom_ld, run_split = TRUE,
    n.cores = as.integer(Sys.getenv("SCPAGWAS_N_CORES", "4")),
    marg = 10000, maf_filter = 0.01, min_clustercells = 10, min.pathway.size = 5, max.pathway.size = 300,
    iters_celltype = as.integer(Sys.getenv("SCPAGWAS_ITERS_CELLTYPE", "200")),
    iters_singlecell = 0, n_topgenes = 1000, singlecell = TRUE, celltype = TRUE, seurat_return = FALSE, remove_outlier = TRUE
  ))

  gpas_file <- file.path(proj_dir, run_dir_rel, "ieu-b-4953_singlecell_scPagwas.gPAS.score.Result.csv")
  gpas_dt <- fread(gpas_file)
  if (!"cellnames" %in% names(gpas_dt)) setnames(gpas_dt, grep("cell", names(gpas_dt), ignore.case = TRUE, value = TRUE)[1], "cellnames")
  if (!"scPagwas.gPAS.score" %in% names(gpas_dt)) setnames(gpas_dt, grep("gPAS|score", names(gpas_dt), ignore.case = TRUE, value = TRUE)[1], "scPagwas.gPAS.score")
  setkey(gpas_dt, cellnames)
  gpas <- gpas_dt[colnames(seu), scPagwas.gPAS.score]
  names(gpas) <- colnames(seu)
  seu$scPagwas.gPAS.score <- gpas

  expr <- tryCatch(
    SeuratObject::GetAssayData(seu, assay = "RNA", layer = "data"),
    error = function(e) SeuratObject::GetAssayData(seu, assay = "RNA", slot = "data")
  )
  valid <- is.finite(gpas)
  x <- expr[, valid, drop = FALSE]
  y <- gpas[valid] - mean(gpas[valid])
  gene_sum <- Matrix::rowSums(x)
  gene_sq <- Matrix::rowSums(x ^ 2)
  gene_ss <- gene_sq - (gene_sum ^ 2) / ncol(x)
  pcc <- as.numeric((x %*% y) / sqrt(gene_ss * sum(y ^ 2)))
  pcc[!is.finite(pcc)] <- NA_real_
  pcc_dt <- data.table(gene = rownames(x), PCC = pcc)
  setorder(pcc_dt, -PCC)
  fwrite(pcc_dt, gene_pcc_out, sep = "\t")
  n_top <- min(1000L, sum(is.finite(pcc_dt$PCC)))
  top <- pcc_dt[is.finite(PCC)][order(-PCC)][seq_len(n_top), gene]
  down <- pcc_dt[is.finite(PCC)][order(PCC)][seq_len(n_top), gene]
  seu <- AddModuleScore(seu, assay = "RNA", features = list(top, down), name = c("scPagwas.TRS.Score", "scPagwas.downTRS.Score"))

  umap_dt <- as.data.table(umap, keep.rownames = "Cell")
  setnames(umap_dt, names(umap_dt)[2:3], c("UMAP_1", "UMAP_2"))
  cell_scores <- as.data.table(seu@meta.data[, c("orig.ident", "sample", "site", "patient", "celltype", "scPagwas.TRS.Score1", "scPagwas.gPAS.score"), drop = FALSE], keep.rownames = "Cell")
  setnames(cell_scores, "scPagwas.TRS.Score1", "scPagwas_TRS")
  cell_scores <- merge(cell_scores, umap_dt, by = "Cell", all.x = TRUE, sort = FALSE)
  saveRDS(seu, seurat_out)
} else {
  cell_scores <- fread(cell_score_out)
}

postprocess_scores(cell_scores)
message("Block02 scPagwas/TRS complete: ", file.path(out_dir, "summary.txt"))
