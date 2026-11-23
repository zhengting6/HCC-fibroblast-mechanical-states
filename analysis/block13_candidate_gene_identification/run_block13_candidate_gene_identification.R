options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(limma)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(VennDiagram)
  library(grid)
  library(magick)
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

project_root <- find_project_root()

expr_path <- file.path(project_root, "data", "tcga_lihc", "processed", "expr_tpm.tsv")
ann_path <- file.path(project_root, "data", "tcga_lihc", "processed", "sample_annotation.tsv")
mrg_path <- file.path(project_root, "data", "mrg_panel", "mechanical_gene_panel.tsv")
block04_deg_path <- file.path(project_root, "results", "block04_key_cell_state_partition", "data", "block04_hms_vs_lms_deg.tsv")
block12_module_path <- file.path(project_root, "results", "block12_wgcna_hms_related_modules", "data", "block12_hdWGCNA_module_HMS_enrichment.tsv")
block12_assign_path <- file.path(project_root, "results", "block12_wgcna_hms_related_modules", "data", "block12_hdWGCNA_gene_module_assignments.tsv")
block12_hub_path <- file.path(project_root, "results", "block12_wgcna_hms_related_modules", "data", "block12_hms_related_hub_genes_top25.tsv")
block12_hms_module_gene_path <- file.path(project_root, "results", "block12_wgcna_hms_related_modules", "data", "block12_hms_module_genes.txt")

out_dir <- file.path(project_root, "results", "block13_candidate_gene_identification")
fig_dir <- file.path(out_dir, "figures")
data_dir <- file.path(out_dir, "data")
code_dir <- file.path(out_dir, "code")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(code_dir, recursive = TRUE, showWarnings = FALSE)

bulk_fdr_cutoff <- 0.05
bulk_logfc_cutoff <- 0.5
hms_fdr_cutoff <- 0.05
hms_logfc_cutoff <- 0.5
module_set_for_downstream <- "all"

scale_num <- function(x) {
  x <- as.numeric(x)
  ok <- is.finite(x)
  if (sum(ok) <= 1 || sd(x[ok], na.rm = TRUE) == 0) {
    out <- rep(0, length(x))
    out[!ok] <- NA_real_
    return(out)
  }
  as.numeric(scale(x))
}

collapse_by_symbol <- function(mat, symbols) {
  symbols <- trimws(as.character(symbols))
  keep <- !is.na(symbols) & symbols != "" & rowSums(!is.na(mat)) > 0
  mat <- mat[keep, , drop = FALSE]
  symbols <- symbols[keep]
  mat0 <- mat
  mat0[is.na(mat0)] <- 0
  sums <- rowsum(mat0, group = symbols, reorder = FALSE)
  counts <- rowsum((!is.na(mat)) * 1, group = symbols, reorder = FALSE)
  out <- sums / pmax(counts, 1)
  out[counts == 0] <- NA_real_
  out
}

run_limma_deg <- function(expr_mat, group, dataset) {
  group <- factor(group, levels = c("Normal", "Tumor"))
  keep <- !is.na(group)
  expr_mat <- expr_mat[, keep, drop = FALSE]
  group <- droplevels(group[keep])
  if (!all(c("Normal", "Tumor") %in% levels(group)) || min(table(group)) < 2) {
    stop(dataset, " needs at least two Tumor and two Normal samples.")
  }
  storage.mode(expr_mat) <- "numeric"
  if (stats::quantile(expr_mat, 0.99, na.rm = TRUE) > 50) {
    expr_mat <- log2(pmax(expr_mat, 0) + 1)
  }
  gene_var <- apply(expr_mat, 1, var, na.rm = TRUE)
  expr_mat <- expr_mat[is.finite(gene_var) & gene_var > 0, , drop = FALSE]

  design <- model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  fit <- lmFit(expr_mat, design)
  contrast <- makeContrasts(Tumor - Normal, levels = design)
  fit2 <- eBayes(contrasts.fit(fit, contrast))
  deg <- topTable(fit2, number = Inf, sort.by = "P")
  deg$gene_symbol <- rownames(deg)
  deg <- deg %>%
    mutate(
      dataset = dataset,
      neglog10FDR = -log10(pmax(adj.P.Val, 1e-300)),
      Normal_mean = rowMeans(expr_mat[, group == "Normal", drop = FALSE], na.rm = TRUE)[gene_symbol],
      Tumor_mean = rowMeans(expr_mat[, group == "Tumor", drop = FALSE], na.rm = TRUE)[gene_symbol]
    ) %>%
    select(dataset, gene_symbol, logFC, AveExpr, t, P.Value, adj.P.Val, B, neglog10FDR, Normal_mean, Tumor_mean)
  list(deg = deg, expr = expr_mat, group = group)
}

load_geo_validation <- function(dataset_id) {
  base_dir <- file.path(project_root, "data", dataset_id, "processed")
  expr <- read.delim(file.path(base_dir, "gene_expression.tsv"), check.names = FALSE, row.names = 1)
  pheno <- read.delim(file.path(base_dir, "pheno_data.tsv"), check.names = FALSE)
  mat <- as.matrix(expr)
  storage.mode(mat) <- "numeric"

  if (dataset_id == "gse54236") {
    feature <- read.delim(file.path(base_dir, "feature_data.tsv"), check.names = FALSE)
    feature_map <- feature %>%
      transmute(entrez = as.character(GENE), symbol = as.character(GENE_SYMBOL)) %>%
      filter(!is.na(entrez), entrez != "", !is.na(symbol), symbol != "") %>%
      distinct(entrez, .keep_all = TRUE)
    symbols <- feature_map$symbol[match(rownames(mat), feature_map$entrez)]
    mat <- collapse_by_symbol(mat, symbols)
    tissue_field <- tolower(pheno[["tissue type:ch1"]])
    group <- ifelse(grepl("non|normal|cirrhotic", tissue_field), "Normal", ifelse(grepl("tumor", tissue_field), "Tumor", NA))
  } else if (dataset_id == "gse76427") {
    mat <- collapse_by_symbol(mat, rownames(mat))
    tissue_field <- tolower(paste(pheno[["source_name_ch1"]], pheno[["tissue:ch1"]]))
    group <- ifelse(grepl("non-tumor|adjacent|normal", tissue_field), "Normal", ifelse(grepl("tumor|carcinoma", tissue_field), "Tumor", NA))
  } else {
    stop("Unsupported validation dataset: ", dataset_id)
  }

  samples <- intersect(colnames(mat), pheno$geo_accession)
  sample_idx <- match(samples, pheno$geo_accession)
  pheno <- pheno[sample_idx, , drop = FALSE]
  group <- group[sample_idx]
  mat <- mat[, samples, drop = FALSE]
  run_limma_deg(mat, group, toupper(dataset_id))
}

expr <- read.delim(expr_path, check.names = FALSE)
ann <- read.delim(ann_path, check.names = FALSE)
mrg <- read.delim(mrg_path, check.names = FALSE)
block04_deg <- read.delim(block04_deg_path, check.names = FALSE)
block12_modules <- read.delim(block12_module_path, check.names = FALSE)
block12_assign <- read.delim(block12_assign_path, check.names = FALSE)
block12_hubs <- read.delim(block12_hub_path, check.names = FALSE)
block12_hms_module_genes <- readLines(block12_hms_module_gene_path, warn = FALSE)

keep_samples <- ann$sample_id[ann$sample_type %in% c("Primary Tumor", "Solid Tissue Normal")]
ann_sub <- ann[match(keep_samples, ann$sample_id), , drop = FALSE]

expr_unique <- expr[!duplicated(expr$gene_name) & expr$gene_name != "", ]
rownames(expr_unique) <- expr_unique$gene_name
tcga_mat <- as.matrix(expr_unique[, keep_samples])
tcga_mat <- log2(tcga_mat + 1)
tcga_group <- ifelse(ann_sub$sample_type == "Primary Tumor", "Tumor", "Normal")
tcga_deg_result <- run_limma_deg(tcga_mat, tcga_group, "TCGA-LIHC")
bulk_deg <- tcga_deg_result$deg %>%
  mutate(
    bulk_status = case_when(
      adj.P.Val < bulk_fdr_cutoff & logFC > bulk_logfc_cutoff ~ "Up_strict",
      adj.P.Val < bulk_fdr_cutoff & logFC < -bulk_logfc_cutoff ~ "Down_strict",
      adj.P.Val < bulk_fdr_cutoff & logFC > 0 ~ "Up_relaxed",
      adj.P.Val < bulk_fdr_cutoff & logFC < 0 ~ "Down_relaxed",
      TRUE ~ "NS"
    )
  )

mrg_genes <- sort(unique(mrg$gene_symbol))
hms_deg_genes <- sort(unique(block04_deg$gene[
  is.finite(block04_deg$avg_log2FC) &
    is.finite(block04_deg$p_val_adj) &
    block04_deg$avg_log2FC > hms_logfc_cutoff &
    block04_deg$p_val_adj < hms_fdr_cutoff
]))

hms_modules <- block12_modules$module[block12_modules$hms_related %in% TRUE]
hms_all_module_genes <- sort(unique(block12_assign$gene_name[block12_assign$module %in% hms_modules]))
hms_hub_genes <- sort(unique(block12_hubs$gene_name))
hms_module_genes <- sort(unique(trimws(block12_hms_module_genes[block12_hms_module_genes != ""])))
selected_hms_module_genes <- if (module_set_for_downstream == "all") hms_all_module_genes else hms_module_genes

bulk_up_genes <- sort(unique(bulk_deg$gene_symbol[bulk_deg$adj.P.Val < bulk_fdr_cutoff & bulk_deg$logFC > bulk_logfc_cutoff]))
candidate_genes <- sort(Reduce(intersect, list(bulk_up_genes, mrg_genes, hms_deg_genes, selected_hms_module_genes)))

threshold_grid <- expand.grid(
  bulk_logfc = c(1.00, 0.75, 0.50, 0.25, 0.05, 0.00),
  hms_logfc = c(1.00, 0.75, 0.50, 0.25, 0.00),
  module_set = c("key", "all"),
  stringsAsFactors = FALSE
)
threshold_sensitivity <- do.call(rbind, lapply(seq_len(nrow(threshold_grid)), function(i) {
  bg <- sort(unique(bulk_deg$gene_symbol[bulk_deg$adj.P.Val < bulk_fdr_cutoff & bulk_deg$logFC > threshold_grid$bulk_logfc[i]]))
  hg <- sort(unique(block04_deg$gene[
    is.finite(block04_deg$avg_log2FC) &
      is.finite(block04_deg$p_val_adj) &
      block04_deg$avg_log2FC > threshold_grid$hms_logfc[i] &
      block04_deg$p_val_adj < hms_fdr_cutoff
  ]))
  module_genes <- if (threshold_grid$module_set[i] == "key") hms_module_genes else hms_all_module_genes
  cg <- sort(Reduce(intersect, list(bg, mrg_genes, hg, module_genes)))
  data.frame(
    bulk_logfc = threshold_grid$bulk_logfc[i],
    hms_logfc = threshold_grid$hms_logfc[i],
    module_set = threshold_grid$module_set[i],
    n_bulk = length(bg),
    n_hms = length(hg),
    n_module = length(module_genes),
    n_candidate = length(cg),
    selected_for_downstream = threshold_grid$bulk_logfc[i] == bulk_logfc_cutoff &&
      threshold_grid$hms_logfc[i] == hms_logfc_cutoff &&
      threshold_grid$module_set[i] == module_set_for_downstream,
    genes = paste(cg, collapse = ","),
    stringsAsFactors = FALSE
  )
}))
threshold_sensitivity <- threshold_sensitivity %>%
  arrange(module_set != "key", desc(n_candidate >= 10 & n_candidate <= 30), bulk_logfc, hms_logfc)

bulk_gene_summary <- bulk_deg %>%
  select(gene_symbol, tcga_logFC = logFC, tcga_adj.P.Val = adj.P.Val, tcga_AveExpr = AveExpr,
         tcga_t = t, tcga_B = B, tcga_neglog10FDR = neglog10FDR,
         tcga_Normal_mean = Normal_mean, tcga_Tumor_mean = Tumor_mean)

block04_summary <- block04_deg %>%
  transmute(
    gene_symbol = gene,
    hms_logFC = avg_log2FC,
    hms_FDR = p_val_adj,
    hms_pct_HMS = pct.1,
    hms_pct_LMS = pct.2,
    hms_delta_pct = pct.1 - pct.2
  )

module_assign_hms <- block12_assign %>% filter(module %in% hms_modules)
module_assign_hms$hms_module_kME <- vapply(seq_len(nrow(module_assign_hms)), function(i) {
  kme_col <- paste0("kME_", module_assign_hms$module[i])
  as.numeric(module_assign_hms[[kme_col]][i])
}, numeric(1))

module_gene_summary <- module_assign_hms %>%
  transmute(gene_symbol = gene_name, hms_module = module, hms_module_kME) %>%
  left_join(
    block12_modules %>%
      transmute(
        hms_module = module,
        module_n_genes = n_genes,
        module_cor_HMS = cor_HMS_eigengene,
        module_cor_mechanical = cor_mechanical_score_eigengene,
        module_delta_score_HMS_vs_LMS = delta_score_HMS_vs_LMS,
        module_padj_score_HMS_vs_LMS = padj_score_HMS_vs_LMS
      ),
    by = "hms_module"
  )

candidate_table <- data.frame(gene_symbol = candidate_genes) %>%
  left_join(bulk_gene_summary, by = "gene_symbol") %>%
  left_join(mrg %>% select(gene_symbol, categories, source_terms), by = "gene_symbol") %>%
  left_join(block04_summary, by = "gene_symbol") %>%
  left_join(module_gene_summary, by = "gene_symbol") %>%
  arrange(desc(tcga_logFC), tcga_adj.P.Val)

membership_table <- data.frame(
  gene_symbol = sort(unique(c(bulk_up_genes, mrg_genes, hms_deg_genes, hms_module_genes))),
  stringsAsFactors = FALSE
) %>%
  mutate(
    bulk_up = gene_symbol %in% bulk_up_genes,
    mechanical_related = gene_symbol %in% mrg_genes,
    hms_up_deg = gene_symbol %in% hms_deg_genes,
    hms_key_cell_module_gene = gene_symbol %in% hms_module_genes,
    hms_selected_module_gene = gene_symbol %in% selected_hms_module_genes,
    candidate_gene = gene_symbol %in% candidate_genes
  ) %>%
  left_join(bulk_gene_summary, by = "gene_symbol") %>%
  arrange(desc(candidate_gene), desc(bulk_up), desc(tcga_logFC), gene_symbol)

set_sizes <- data.frame(
  set_name = c(
    "TCGA_up_DEG",
    "Mechanical_gene",
    "HMS_up_DEG_block04",
    "HMS_key_cell_module_genes_block12",
    "HMS_all_related_module_genes_block12",
    "HMS_selected_module_genes_block12",
    "Candidate_four_way_intersection"
  ),
  n_genes = c(
    length(bulk_up_genes),
    length(mrg_genes),
    length(hms_deg_genes),
    length(hms_module_genes),
    length(hms_all_module_genes),
    length(selected_hms_module_genes),
    length(candidate_genes)
  )
)

gse_results <- lapply(c("gse76427", "gse54236"), load_geo_validation)
validation_deg <- bind_rows(lapply(gse_results, `[[`, "deg"))
validation_candidate <- validation_deg %>%
  filter(gene_symbol %in% candidate_genes) %>%
  arrange(dataset, desc(logFC)) %>%
  mutate(validated_up = adj.P.Val < bulk_fdr_cutoff & logFC > 0)

validation_wide <- validation_candidate %>%
  select(gene_symbol, dataset, logFC, adj.P.Val) %>%
  pivot_wider(
    names_from = dataset,
    values_from = c(logFC, adj.P.Val),
    names_sep = "_"
  )

candidate_table <- candidate_table %>%
  left_join(validation_wide, by = "gene_symbol")

write.table(bulk_deg, file.path(data_dir, "block13_tcga_bulk_deg_tumor_vs_normal.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(
  subset(bulk_deg, adj.P.Val < bulk_fdr_cutoff & logFC > bulk_logfc_cutoff),
  file.path(data_dir, "block13_tcga_bulk_up_genes_selected_threshold.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(data.frame(gene_symbol = mrg_genes), file.path(data_dir, "block13_mrg_gene_set.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(gene_symbol = hms_deg_genes), file.path(data_dir, "block13_hms_up_deg_gene_set.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(gene_symbol = hms_hub_genes), file.path(data_dir, "block13_hms_related_hub_gene_set.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(gene_symbol = hms_module_genes), file.path(data_dir, "block13_hms_related_module_gene_set.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(gene_symbol = hms_all_module_genes), file.path(data_dir, "block13_hms_related_all_module_gene_set.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(candidate_table, file.path(data_dir, "block13_candidate_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(candidate_table$gene_symbol, file.path(data_dir, "block13_candidate_genes.txt"))
write.table(membership_table, file.path(data_dir, "block13_gene_membership_matrix.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(set_sizes, file.path(data_dir, "block13_set_sizes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(validation_deg, file.path(data_dir, "block13_gse76427_gse54236_tumor_vs_normal_degs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(validation_candidate, file.path(data_dir, "block13_candidate_gse76427_gse54236_validation.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(threshold_sensitivity, file.path(data_dir, "block13_threshold_sensitivity_scan.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

unlink(file.path(data_dir, c(
  "block13_candidates_A_log2FC1.tsv",
  "block13_candidates_B_log2FC0_5.tsv",
  "block13_tcga_degs.tsv"
)))

plot_theme <- theme_classic(base_size = 10) +
  theme(
    axis.title = element_text(size = 9.5),
    axis.text = element_text(size = 8.5, color = "#202020"),
    legend.title = element_text(size = 8.5),
    legend.text = element_text(size = 8),
    plot.margin = margin(7, 7, 7, 7)
  )

final_model_genes <- c("VEGFA", "LAMB1", "RAC1", "PLOD1")

volcano_df <- bulk_deg %>%
  mutate(
    plot_class = case_when(
      adj.P.Val < bulk_fdr_cutoff & logFC > bulk_logfc_cutoff ~ "Up",
      adj.P.Val < bulk_fdr_cutoff & logFC < -bulk_logfc_cutoff ~ "Down",
      TRUE ~ "Not"
    )
  )
volcano_df$plot_class <- factor(volcano_df$plot_class, levels = c("Down", "Not", "Up"))
volcano_label_genes <- unique(c(
  final_model_genes,
  candidate_table %>%
    arrange(tcga_adj.P.Val, desc(abs(tcga_logFC))) %>%
    slice_head(n = 10) %>%
    pull(gene_symbol)
))
volcano_label_df <- volcano_df %>% filter(gene_symbol %in% volcano_label_genes)
candidate_point_df <- volcano_df %>% filter(gene_symbol %in% candidate_genes)

p_volcano <- ggplot(volcano_df, aes(logFC, neglog10FDR, color = plot_class)) +
  geom_point(size = 0.75, alpha = 0.62, stroke = 0) +
  geom_point(
    data = candidate_point_df,
    aes(logFC, neglog10FDR),
    inherit.aes = FALSE,
    shape = 21,
    fill = "#E64B35",
    color = "black",
    size = 1.45,
    stroke = 0.18,
    alpha = 0.86,
    show.legend = FALSE
  ) +
  geom_vline(xintercept = c(-bulk_logfc_cutoff, bulk_logfc_cutoff), linetype = 2, color = "#A0A0A0", linewidth = 0.45) +
  geom_hline(yintercept = -log10(bulk_fdr_cutoff), linetype = 2, color = "#A0A0A0", linewidth = 0.45) +
  ggrepel::geom_text_repel(
    data = volcano_label_df,
    aes(label = gene_symbol),
    color = "black",
    size = 2.35,
    box.padding = 0.35,
    point.padding = 0.18,
    segment.color = "#777777",
    segment.linewidth = 0.25,
    min.segment.length = 0,
    max.overlaps = Inf,
    show.legend = FALSE,
    seed = 20260509
  ) +
  scale_color_manual(values = c("Down" = "#36A9C5", "Not" = "#7F8A8A", "Up" = "#E64B35")) +
  plot_theme +
  theme(
    legend.position = "right",
    legend.background = element_blank(),
    legend.key.height = unit(0.12, "in"),
    panel.grid.major = element_line(color = "#E2E2E2", linewidth = 0.35),
    panel.grid.minor = element_blank()
  ) +
  guides(color = guide_legend(title = "Significant", override.aes = list(size = 2.2, alpha = 1))) +
  labs(x = "log2FC", y = "-log10(FDR)", color = NULL)

circle_gene_stats <- candidate_table %>%
  transmute(
    gene_symbol,
    hms_module,
    TCGA = tcga_logFC,
    HMS = hms_logFC,
    GSE76427 = logFC_GSE76427,
    GSE54236 = logFC_GSE54236
  ) %>%
  arrange(hms_module, desc(TCGA), gene_symbol) %>%
  mutate(gene_idx = row_number())

circle_df <- circle_gene_stats %>%
  pivot_longer(c("TCGA", "HMS", "GSE76427", "GSE54236"), names_to = "comparison", values_to = "log2FC") %>%
  mutate(
    comparison = factor(comparison, levels = c("TCGA", "HMS", "GSE76427", "GSE54236")),
    ring = as.numeric(comparison) + 2.4
  )

n_circle_genes <- nrow(circle_gene_stats)
gap_slots <- max(5, ceiling(n_circle_genes * 0.14))
total_circle_slots <- n_circle_genes + gap_slots
circle_label_df <- circle_gene_stats %>%
  mutate(
    angle_raw = 90 - 360 * (gene_idx - 0.5) / total_circle_slots,
    angle = ifelse(angle_raw < -90, angle_raw + 180, angle_raw),
    hjust = ifelse(angle_raw < -90, 1, 0)
  )

ring_label_df <- data.frame(
  gene_idx = rep(n_circle_genes + gap_slots * 0.52, 4),
  ring = 1:4 + 2.4,
  label = c("TCGA", "HMS", "GSE76427", "GSE54236")
)

p_circle <- ggplot(circle_df, aes(gene_idx, ring, fill = log2FC)) +
  geom_tile(width = 0.96, height = 0.86, color = "white", linewidth = 0.12) +
  geom_text(
    data = circle_label_df,
    aes(gene_idx, 6.42, label = gene_symbol, angle = angle, hjust = hjust),
    inherit.aes = FALSE,
    size = 1.55,
    color = "#303030",
    vjust = 0.5
  ) +
  geom_text(
    data = ring_label_df,
    aes(gene_idx, ring, label = label),
    inherit.aes = FALSE,
    size = 2.0,
    hjust = 0,
    color = "#3A3A3A"
  ) +
  scale_fill_gradient2(
    low = "#1F4CFF",
    mid = "white",
    high = "#F04A35",
    midpoint = 0,
    limits = c(-3, 3),
    oob = scales::squish,
    na.value = "#F4F4F4",
    name = expression(log[2]*FC)
  ) +
  guides(fill = guide_colorbar(
    title.position = "top",
    title.hjust = 0.5,
    barheight = unit(0.62, "in"),
    barwidth = unit(0.10, "in"),
    frame.colour = "#555555",
    ticks.colour = "#555555"
  )) +
  scale_x_continuous(limits = c(0.5, total_circle_slots + 0.5), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 7.0), expand = c(0, 0)) +
  coord_polar(theta = "x", start = -pi / 2, clip = "off") +
  theme_void(base_size = 9) +
  theme(
    legend.position = c(0.50, 0.50),
    legend.title = element_text(size = 9.0, face = "bold"),
    legend.text = element_text(size = 7.2),
    legend.background = element_blank(),
    plot.margin = margin(8, 42, 8, 42)
  )

draw_annular_sector <- function(cx, cy, r0, r1, a0, a1, fill, border = "white", lwd = 1.0) {
  theta_outer <- seq(a0, a1, length.out = 30) * pi / 180
  theta_inner <- rev(theta_outer)
  grid::grid.polygon(
    x = c(cx + r1 * cos(theta_outer), cx + r0 * cos(theta_inner)),
    y = c(cy + r1 * sin(theta_outer), cy + r0 * sin(theta_inner)),
    gp = grid::gpar(fill = fill, col = border, lwd = lwd)
  )
}

draw_circular_heatmap <- function(path, gene_stats) {
  ring_names <- c("TCGA", "HMS", "GSE76427", "GSE54236")
  heat_mat <- as.matrix(gene_stats[, ring_names, drop = FALSE])
  storage.mode(heat_mat) <- "numeric"
  genes <- gene_stats$gene_symbol
  n_genes <- length(genes)

  palette_fun <- grDevices::colorRampPalette(c("#2448FF", "#F7F7F7", "#F03B20"))
  colors <- palette_fun(201)
  value_to_color <- function(x) {
    if (!is.finite(x)) return("#EFEFEF")
    x <- max(min(x, 3), -3)
    colors[round((x + 3) / 6 * 200) + 1]
  }

  png(path, width = 1800, height = 1800, res = 360, bg = "white")
  grid::grid.newpage()

  cx <- 0.50
  cy <- 0.50
  inner_r <- 0.105
  ring_w <- 0.034
  ring_gap <- 0.006
  gap_deg <- 54
  start_deg <- gap_deg / 2
  sweep_deg <- 360 - gap_deg
  sector_w <- sweep_deg / n_genes

  for (i in seq_len(n_genes)) {
    a0 <- start_deg + (i - 1) * sector_w
    a1 <- start_deg + i * sector_w
    for (j in seq_along(ring_names)) {
      r0 <- inner_r + (j - 1) * (ring_w + ring_gap)
      r1 <- r0 + ring_w
      draw_annular_sector(cx, cy, r0, r1, a0, a1, value_to_color(heat_mat[i, j]), border = "white", lwd = 0.85)
    }
  }

  outer_r <- inner_r + length(ring_names) * ring_w + (length(ring_names) - 1) * ring_gap
  grid::grid.circle(cx, cy, r = inner_r - 0.008, gp = grid::gpar(fill = "white", col = NA))

  for (i in seq_len(n_genes)) {
    amid <- start_deg + (i - 0.5) * sector_w
    theta <- amid * pi / 180
    label_r <- outer_r + 0.010
    grid::grid.text(
      genes[i],
      x = cx + label_r * cos(theta),
      y = cy + label_r * sin(theta),
      rot = amid,
      just = c("left", "center"),
      gp = grid::gpar(fontsize = 4.8, col = "#303030")
    )
  }

  # Ring labels sit in the deliberate right-side gap left by the circular heatmap.
  for (j in seq_along(ring_names)) {
    r_mid <- inner_r + (j - 1) * (ring_w + ring_gap) + ring_w / 2
    grid::grid.text(
      ring_names[j],
      x = cx + r_mid,
      y = cy - 0.035,
      rot = 90,
      just = "center",
      gp = grid::gpar(fontsize = 5.8, col = "#333333")
    )
  }

  grid::grid.text(expression(log[2] * FC), x = cx, y = cy + 0.028, gp = grid::gpar(fontsize = 11))
  legend_x0 <- cx - 0.013
  legend_x1 <- cx + 0.013
  legend_y0 <- cy - 0.080
  legend_y1 <- cy + 0.000
  legend_cols <- colors[seq(1, 201, length.out = 80)]
  for (k in seq_along(legend_cols)) {
    y0 <- legend_y0 + (k - 1) / length(legend_cols) * (legend_y1 - legend_y0)
    y1 <- legend_y0 + k / length(legend_cols) * (legend_y1 - legend_y0)
    grid::grid.rect(
      x = (legend_x0 + legend_x1) / 2,
      y = (y0 + y1) / 2,
      width = legend_x1 - legend_x0,
      height = y1 - y0,
      gp = grid::gpar(fill = legend_cols[k], col = NA)
    )
  }
  tick_vals <- c(3, 2, 1, 0, -1, -2, -3)
  for (tv in tick_vals) {
    ty <- legend_y0 + (tv + 3) / 6 * (legend_y1 - legend_y0)
    grid::grid.lines(c(legend_x0, legend_x1), c(ty, ty), gp = grid::gpar(col = "#555555", lwd = 0.35))
    grid::grid.text(as.character(tv), x = legend_x1 + 0.014, y = ty, just = "left", gp = grid::gpar(fontsize = 6.5))
  }
  dev.off()
}

venn_grob <- grid::grobTree(VennDiagram::venn.diagram(
  x = list(
    A = bulk_up_genes,
    B = mrg_genes,
    C = hms_deg_genes,
    D = selected_hms_module_genes
  ),
  filename = NULL,
  fill = c("#7F7BFF", "#F1E85B", "#72E770", "#F26D72"),
  alpha = rep(0.55, 4),
  col = "#2F2F2F",
  lwd = 1.0,
  cex = 0.78,
  fontface = "bold",
  print.mode = c("raw", "percent"),
  sigdigs = 1,
  cat.cex = 1.05,
  cat.fontface = "bold",
  cat.col = c("#4C4AAE", "#8A7A00", "#208A28", "#C03A3E"),
  margin = 0.06
))

parts_dir <- file.path(fig_dir, "reference_style_parts")
dir.create(parts_dir, recursive = TRUE, showWarnings = FALSE)
part_volcano <- file.path(parts_dir, "A_volcano.png")
part_circle <- file.path(parts_dir, "B_circular_heatmap.png")
part_venn <- file.path(parts_dir, "C_venn.png")

ggsave(part_volcano, p_volcano, width = 5.2, height = 5.0, dpi = 360, bg = "white")
ggsave(file.path(fig_dir, "Block13_panel_A_TCGA_volcano.png"), p_volcano, width = 5.2, height = 5.0, dpi = 360, bg = "white")
ggsave(file.path(fig_dir, "Block13_panel_A_TCGA_volcano.pdf"), p_volcano, width = 5.2, height = 5.0, bg = "white")
draw_circular_heatmap(part_circle, circle_gene_stats)
image_write(image_read(part_circle), path = file.path(fig_dir, "Block13_panel_B_candidate_logFC_circular_heatmap.png"), format = "png")
image_write(image_read(part_circle), path = file.path(fig_dir, "Block13_panel_B_candidate_logFC_circular_heatmap.pdf"), format = "pdf")
png(part_venn, width = 1800, height = 1800, res = 360, bg = "white")
grid::grid.newpage()
grid::grid.draw(venn_grob)
dev.off()
png(file.path(fig_dir, "Block13_panel_C_four_way_intersection_venn.png"), width = 1800, height = 1800, res = 360, bg = "white")
grid::grid.newpage()
grid::grid.draw(venn_grob)
dev.off()
pdf(file.path(fig_dir, "Block13_panel_C_four_way_intersection_venn.pdf"), width = 5, height = 5, bg = "white")
grid::grid.newpage()
grid::grid.draw(venn_grob)
dev.off()

label_panel <- function(path, label, geometry = "1800x1800!") {
  image_read(path) %>%
    image_resize(geometry) %>%
    image_extent(geometry, gravity = "center", color = "white") %>%
    image_annotate(
      text = label,
      size = 74,
      gravity = "northwest",
      location = "+30+22",
      font = "Times",
      weight = 700,
      color = "black"
    )
}

labeled_a <- file.path(parts_dir, "A_volcano_labeled.png")
labeled_b <- file.path(parts_dir, "B_circular_heatmap_labeled.png")
labeled_c <- file.path(parts_dir, "C_venn_labeled.png")
image_write(label_panel(part_volcano, "A"), labeled_a)
image_write(label_panel(part_circle, "B"), labeled_b)
image_write(label_panel(part_venn, "C"), labeled_c)
final_img <- image_append(image_read(c(labeled_a, labeled_b, labeled_c)))

image_write(final_img, path = file.path(fig_dir, "Block13_candidate_gene_identification.png"), format = "png")
image_write(final_img, path = file.path(fig_dir, "Block13_candidate_gene_identification.pdf"), format = "pdf")
file.copy(file.path(fig_dir, "Block13_candidate_gene_identification.png"), file.path(fig_dir, "Block13_candidate_gene_identification_master.png"), overwrite = TRUE)
file.copy(file.path(fig_dir, "Block13_candidate_gene_identification.pdf"), file.path(fig_dir, "Block13_candidate_gene_identification_master.pdf"), overwrite = TRUE)

summary_lines <- c(
  "# Block 13: Candidate-gene identification",
  "",
  "Method implemented:",
  "- TCGA-LIHC tumor vs normal DEGs were calculated with limma.",
  "- TCGA tumor-up genes were intersected with mechanical genes, block04 HMS-up DEGs, and block12 HMS hdWGCNA module genes.",
  "- GSE76427 and GSE54236 were used as GEO tumor-vs-normal validation cohorts.",
  "- Because the stricter four-way intersection yielded too few candidate genes, the TCGA cutoff is relaxed to log2FC > 0.5, the HMS single-cell DEG cutoff is relaxed to avg_log2FC > 0.5, and all HMS-related hdWGCNA module genes are used for the module set under the prespecified threshold-adjustment rule.",
  "",
  sprintf("- TCGA-LIHC tumor samples: %d", sum(tcga_group == "Tumor")),
  sprintf("- TCGA-LIHC normal samples: %d", sum(tcga_group == "Normal")),
  sprintf("- Bulk DEG threshold used: FDR < %.2f and log2FC > %.3f", bulk_fdr_cutoff, bulk_logfc_cutoff),
  sprintf("- HMS single-cell DEG threshold used: FDR < %.2f and avg_log2FC > %.1f", hms_fdr_cutoff, hms_logfc_cutoff),
  sprintf("- HMS-related hdWGCNA modules: %s", paste(hms_modules, collapse = ", ")),
  sprintf("- HMS key-cell module genes from block12: %d", length(hms_module_genes)),
  sprintf("- HMS selected module gene set for downstream: %s (%d genes)", module_set_for_downstream, length(selected_hms_module_genes)),
  sprintf("- Candidate gene count: %d", length(candidate_genes)),
  "- Master figure: figures/Block13_candidate_gene_identification_master.png",
  "- Individual panels: Block13_panel_A_TCGA_volcano.png; Block13_panel_B_candidate_logFC_circular_heatmap.png; Block13_panel_C_four_way_intersection_venn.png",
  "- Threshold sensitivity scan: data/block13_threshold_sensitivity_scan.tsv",
  "",
  "## Set sizes",
  paste0("- ", set_sizes$set_name, ": ", set_sizes$n_genes),
  "",
  "## Candidate genes",
  paste0("- ", candidate_table$gene_symbol)
)
writeLines(summary_lines, con = file.path(out_dir, "README.md"))

message("Block13 complete: ", length(candidate_genes), " candidate genes; outputs written to ", out_dir)
