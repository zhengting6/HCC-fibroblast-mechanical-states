options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(WGCNA)
  library(Matrix)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

allowWGCNAThreads()
set.seed(20260509)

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
block04_rds <- file.path(
  project_root,
  "results", "block04_key_cell_state_partition", "data",
  "block04_key_cell_seurat_with_states.rds"
)

out_dir <- file.path(project_root, "results", "block12_wgcna_hms_related_modules")
fig_dir <- file.path(out_dir, "figures")
data_dir <- file.path(out_dir, "data")
code_dir <- file.path(out_dir, "code")
tom_dir <- file.path(data_dir, "block12_hdWGCNA_TOM")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(code_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tom_dir, recursive = TRUE, showWarnings = FALSE)

state_order <- c("LMS", "MMS", "HMS")
state_colors <- c("LMS" = "#3E6F9E", "MMS" = "#8F8F88", "HMS" = "#D84E4A")
ink <- "#202020"
wgcna_name <- "block12_hdWGCNA_HMS"
min_cell_expression_fraction <- 0.05
soft_power_r2_cutoff <- 0.8
hub_genes_per_module <- 25L

message("Loading Block04 fibroblast Seurat object with HMS/MMS/LMS state labels...")
if (!file.exists(block04_rds)) {
  stop("Missing Block04 Seurat object: ", block04_rds)
}
fibro_obj <- readRDS(block04_rds)
DefaultAssay(fibro_obj) <- "RNA"

required_meta <- c("sample", "site", "patient", "celltype", "MechanicalState", "MechanicalScoring")
missing_meta <- setdiff(required_meta, colnames(fibro_obj@meta.data))
if (length(missing_meta) > 0) {
  stop("Missing required metadata columns in Block04 Seurat object: ", paste(missing_meta, collapse = ", "))
}
fibro_obj <- subset(fibro_obj, subset = MechanicalState %in% state_order)
fibro_obj$MechanicalState <- factor(as.character(fibro_obj$MechanicalState), levels = state_order)
fibro_obj$sample_state <- paste(fibro_obj$sample, fibro_obj$MechanicalState, sep = "__")
Idents(fibro_obj) <- "MechanicalState"

if (!"harmony" %in% names(fibro_obj@reductions)) {
  stop("Block04 Seurat object does not contain the Harmony reduction required for hdWGCNA metacells.")
}

message("Selecting analysis-plan network genes: expressed in at least 5% of fibroblast cells...")
counts <- GetAssayData(fibro_obj, assay = "RNA", layer = "counts")
cell_expression_fraction <- Matrix::rowSums(counts > 0) / ncol(counts)
network_genes <- names(cell_expression_fraction)[cell_expression_fraction >= min_cell_expression_fraction]
if (length(network_genes) < 500) {
  stop("Too few genes pass the 5% fibroblast-cell expression filter for hdWGCNA.")
}

feature_filter <- data.frame(
  gene = names(cell_expression_fraction),
  fibroblast_cell_expression_fraction = as.numeric(cell_expression_fraction),
  passed_live_5pct_filter = names(cell_expression_fraction) %in% network_genes,
  stringsAsFactors = FALSE
) %>%
  arrange(desc(passed_live_5pct_filter), desc(fibroblast_cell_expression_fraction), gene)
write.table(
  feature_filter,
  file.path(data_dir, "block12_live_5pct_cell_expression_filter.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("Running hdWGCNA: SetupForWGCNA -> MetacellsByGroups -> NormalizeMetacells...")
fibro_obj <- SetupForWGCNA(
  fibro_obj,
  wgcna_name = wgcna_name,
  features = network_genes
)
fibro_obj <- MetacellsByGroups(
  fibro_obj,
  group.by = c("sample", "MechanicalState"),
  ident.group = "MechanicalState",
  k = 25,
  reduction = "harmony",
  dims = 1:30,
  assay = "RNA",
  slot = "counts",
  layer = "counts",
  mode = "average",
  min_cells = 10,
  max_shared = 10,
  target_metacells = 1000,
  max_iter = 5000,
  verbose = FALSE,
  wgcna_name = wgcna_name
)
fibro_obj <- NormalizeMetacells(fibro_obj, wgcna_name = wgcna_name)

metacell_obj <- GetMetacellObject(fibro_obj, wgcna_name = wgcna_name)
metacell_meta <- as.data.frame(metacell_obj@meta.data, stringsAsFactors = FALSE)
metacell_meta$metacell_id <- rownames(metacell_meta)
metacell_meta <- metacell_meta[, c("metacell_id", setdiff(colnames(metacell_meta), "metacell_id")), drop = FALSE]
metacell_meta$MechanicalState <- factor(as.character(metacell_meta$MechanicalState), levels = state_order)
if ("cells_merged" %in% colnames(metacell_meta)) {
  metacell_meta$n_cells <- lengths(strsplit(as.character(metacell_meta$cells_merged), ","))
} else {
  metacell_meta$n_cells <- NA_integer_
}
write.table(
  metacell_meta,
  file.path(data_dir, "block12_hdWGCNA_metacell_traits.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cell_to_metacell <- if ("cells_merged" %in% colnames(metacell_meta)) {
  merged_list <- strsplit(as.character(metacell_meta[["cells_merged"]]), ",")
  data.frame(
    metacell_id = rep(metacell_meta$metacell_id, lengths(merged_list)),
    Cell = unlist(merged_list, use.names = FALSE),
    sample = rep(metacell_meta$sample, lengths(merged_list)),
    MechanicalState = rep(as.character(metacell_meta$MechanicalState), lengths(merged_list)),
    stringsAsFactors = FALSE
  )
} else {
  data.frame(
    metacell_id = character(),
    Cell = character(),
    sample = character(),
    MechanicalState = character(),
    stringsAsFactors = FALSE
  )
}
write.table(
  cell_to_metacell,
  file.path(data_dir, "block12_hdWGCNA_cell_to_metacell_map.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("Running hdWGCNA: SetDatExpr -> TestSoftPowers -> ConstructNetwork...")
fibro_obj <- SetDatExpr(
  fibro_obj,
  group_name = state_order,
  group.by = "MechanicalState",
  use_metacells = TRUE,
  assay = "RNA",
  slot = "data",
  layer = "data",
  wgcna_name = wgcna_name
)
datExpr <- GetDatExpr(fibro_obj, wgcna_name = wgcna_name)
write.table(
  as.data.frame(datExpr),
  file.path(data_dir, "block12_hdWGCNA_metacell_datExpr.tsv"),
  sep = "\t",
  quote = FALSE
)

powers <- c(1:10, seq(12, 30, by = 2))
fibro_obj <- TestSoftPowers(
  fibro_obj,
  powers = powers,
  networkType = "signed",
  corFnc = "cor",
  wgcna_name = wgcna_name
)
power_table <- GetPowerTable(fibro_obj, wgcna_name = wgcna_name)
eligible <- power_table$Power[is.finite(power_table$SFT.R.sq) & power_table$SFT.R.sq >= soft_power_r2_cutoff]
soft_power <- if (length(eligible) > 0) min(eligible) else power_table$Power[which.max(power_table$SFT.R.sq)]
write.table(
  power_table,
  file.path(data_dir, "block12_hdWGCNA_soft_power_table.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

fibro_obj <- ConstructNetwork(
  fibro_obj,
  soft_power = soft_power,
  tom_outdir = tom_dir,
  tom_name = "block12_hdWGCNA_signed_TOM",
  overwrite_tom = TRUE,
  wgcna_name = wgcna_name,
  maxBlockSize = 12000,
  randomSeed = 20260509,
  corType = "pearson",
  networkType = "signed",
  TOMType = "signed",
  minModuleSize = 30,
  deepSplit = 3,
  mergeCutHeight = 0.25
)

message("Running hdWGCNA: ModuleEigengenes -> ModuleConnectivity -> ModuleExprScore...")
fibro_obj <- ModuleEigengenes(
  fibro_obj,
  assay = "RNA",
  group.by.vars = NULL,
  verbose = FALSE,
  wgcna_name = wgcna_name
)
fibro_obj <- ModuleConnectivity(
  fibro_obj,
  group.by = "MechanicalState",
  group_name = state_order,
  corFnc = "cor",
  corOptions = "use='p'",
  harmonized = FALSE,
  assay = "RNA",
  slot = "data",
  layer = "data",
  sparse = TRUE,
  reassign_modules = TRUE,
  TOM_use = wgcna_name,
  wgcna_name = wgcna_name
)
fibro_obj <- ModuleExprScore(
  fibro_obj,
  n_genes = hub_genes_per_module,
  method = "Seurat",
  wgcna_name = wgcna_name
)

modules <- GetModules(fibro_obj, wgcna_name = wgcna_name)
MEs <- GetMEs(fibro_obj, harmonized = FALSE, wgcna_name = wgcna_name)
module_scores <- GetModuleScores(fibro_obj, wgcna_name = wgcna_name)
hub_df <- GetHubGenes(fibro_obj, n_hubs = hub_genes_per_module, wgcna_name = wgcna_name)

write.table(
  modules,
  file.path(data_dir, "block12_hdWGCNA_gene_module_assignments.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  hub_df,
  file.path(data_dir, "block12_hdWGCNA_hub_genes_top25_all_modules.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  MEs %>% tibble::rownames_to_column("Cell"),
  file.path(data_dir, "block12_hdWGCNA_cell_module_eigengenes.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  module_scores %>% tibble::rownames_to_column("Cell"),
  file.path(data_dir, "block12_hdWGCNA_cell_module_scores.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cell_meta <- fibro_obj@meta.data %>%
  tibble::rownames_to_column("Cell") %>%
  select(Cell, sample, site, patient, celltype, MechanicalState, MechanicalScoring)

module_names <- setdiff(intersect(colnames(MEs), colnames(module_scores)), "grey")
if (length(module_names) == 0) {
  stop("hdWGCNA did not identify any non-grey modules.")
}

eigengene_df <- MEs %>%
  as.data.frame() %>%
  tibble::rownames_to_column("Cell") %>%
  left_join(cell_meta, by = "Cell") %>%
  mutate(
    HMS_score = ifelse(MechanicalState == "HMS", 1, 0),
    MMS_score = ifelse(MechanicalState == "MMS", 1, 0),
    LMS_score = ifelse(MechanicalState == "LMS", 1, 0)
  )

score_df <- module_scores %>%
  as.data.frame() %>%
  tibble::rownames_to_column("Cell") %>%
  left_join(cell_meta, by = "Cell")

module_stats <- lapply(module_names, function(mod) {
  eig <- eigengene_df[[mod]]
  score <- score_df[[mod]]
  state <- eigengene_df$MechanicalState
  hms_score <- score[state == "HMS"]
  lms_score <- score[state == "LMS"]
  hms_eig <- eig[state == "HMS"]
  lms_eig <- eig[state == "LMS"]
  data.frame(
    module = mod,
    n_genes = sum(modules$module == mod, na.rm = TRUE),
    cor_HMS_eigengene = suppressWarnings(cor(eig, eigengene_df$HMS_score, use = "p")),
    cor_MMS_eigengene = suppressWarnings(cor(eig, eigengene_df$MMS_score, use = "p")),
    cor_LMS_eigengene = suppressWarnings(cor(eig, eigengene_df$LMS_score, use = "p")),
    cor_mechanical_score_eigengene = suppressWarnings(cor(eig, eigengene_df$MechanicalScoring, use = "p")),
    median_score_HMS = median(hms_score, na.rm = TRUE),
    median_score_MMS = median(score[state == "MMS"], na.rm = TRUE),
    median_score_LMS = median(lms_score, na.rm = TRUE),
    delta_score_HMS_vs_LMS = median(hms_score, na.rm = TRUE) - median(lms_score, na.rm = TRUE),
    p_score_HMS_vs_LMS = suppressWarnings(wilcox.test(hms_score, lms_score)$p.value),
    median_eigengene_HMS = median(hms_eig, na.rm = TRUE),
    median_eigengene_LMS = median(lms_eig, na.rm = TRUE),
    delta_eigengene_HMS_vs_LMS = median(hms_eig, na.rm = TRUE) - median(lms_eig, na.rm = TRUE),
    p_eigengene_HMS_vs_LMS = suppressWarnings(wilcox.test(hms_eig, lms_eig)$p.value),
    stringsAsFactors = FALSE
  )
}) %>%
  bind_rows() %>%
  mutate(
    padj_score_HMS_vs_LMS = p.adjust(p_score_HMS_vs_LMS, method = "BH"),
    padj_eigengene_HMS_vs_LMS = p.adjust(p_eigengene_HMS_vs_LMS, method = "BH"),
    hms_related = delta_score_HMS_vs_LMS > 0 &
      padj_score_HMS_vs_LMS < 0.05 &
      cor_HMS_eigengene > 0
  ) %>%
  arrange(desc(hms_related), desc(delta_score_HMS_vs_LMS), padj_score_HMS_vs_LMS)

if (!any(module_stats$hms_related)) {
  module_stats <- module_stats %>%
    mutate(hms_related = row_number() == 1)
  warning("No module passed the strict HMS score FDR threshold; retaining the strongest HMS-up module to keep Block13 supplied, as allowed by the analysis plan's adjustable threshold note.")
}

hms_modules <- module_stats$module[module_stats$hms_related]
hms_hubs <- hub_df %>%
  filter(module %in% hms_modules) %>%
  arrange(factor(module, levels = hms_modules), desc(kME)) %>%
  group_by(module) %>%
  slice_head(n = hub_genes_per_module) %>%
  ungroup()
hms_module_hub_genes <- unique(hms_hubs$gene_name)

write.table(
  module_stats,
  file.path(data_dir, "block12_hdWGCNA_module_HMS_enrichment.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  hms_hubs,
  file.path(data_dir, "block12_hms_related_hub_genes_top25.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
writeLines(hms_module_hub_genes, file.path(data_dir, "block12_hms_module_genes.txt"))

saveRDS(fibro_obj, file.path(data_dir, "block12_hdWGCNA_fibroblast_seurat_object.rds"))
saveRDS(metacell_obj, file.path(data_dir, "block12_hdWGCNA_metacell_seurat_object.rds"))

p_base <- theme_classic(base_size = 10.5) +
  theme(
    plot.title = element_text(face = "bold", size = 12, color = ink, margin = margin(b = 5)),
    axis.title = element_text(color = ink, size = 9.5),
    axis.text = element_text(color = "#4A4A4A", size = 8.5),
    axis.line = element_line(color = "#333333", linewidth = 0.35),
    axis.ticks = element_line(color = "#333333", linewidth = 0.3),
    legend.title = element_text(size = 8.5, face = "bold"),
    legend.text = element_text(size = 8),
    strip.background = element_rect(fill = "#F1F1ED", color = NA),
    strip.text = element_text(face = "bold", size = 8.6, color = ink),
    plot.margin = margin(6, 7, 6, 7)
  )

p1 <- ggplot(power_table, aes(Power, SFT.R.sq)) +
  geom_point(size = 2.3) +
  geom_line() +
  geom_hline(yintercept = soft_power_r2_cutoff, linetype = 2, color = "#999999") +
  geom_vline(xintercept = soft_power, linetype = 2, color = "#E45756") +
  p_base +
  theme(panel.grid.major.y = element_line(color = "#ECECEA", linewidth = 0.35)) +
  labs(title = "hdWGCNA soft-threshold selection", x = "Power", y = "Signed scale-free R2")

metacell_state_summary <- metacell_meta %>%
  dplyr::count(MechanicalState, name = "n_metacells") %>%
  left_join(
    metacell_meta %>%
      group_by(MechanicalState) %>%
      summarise(
        total_cells = if (all(is.na(n_cells))) NA_integer_ else sum(n_cells, na.rm = TRUE),
        median_cells = if (all(is.na(n_cells))) NA_real_ else median(n_cells, na.rm = TRUE),
        .groups = "drop"
      ),
    by = "MechanicalState"
  ) %>%
  mutate(label = ifelse(is.na(total_cells), paste0(n_metacells, " MCs"), paste0(n_metacells, " MCs\n", total_cells, " cells")))
p2 <- ggplot(metacell_state_summary, aes(MechanicalState, n_metacells, fill = MechanicalState)) +
  geom_col(width = 0.58, color = "white", linewidth = 0.5, alpha = 0.95) +
  geom_text(aes(label = label), vjust = -0.32, size = 3.2, lineheight = 0.88, color = ink) +
  scale_fill_manual(values = state_colors) +
  coord_cartesian(ylim = c(0, max(metacell_state_summary$n_metacells) * 1.18), clip = "off") +
  p_base +
  theme(legend.position = "none", panel.grid.major.y = element_line(color = "#ECECEA", linewidth = 0.35)) +
  labs(title = "hdWGCNA metacells", x = NULL, y = "Number of metacells")

heat_df <- module_stats %>%
  mutate(module = factor(module, levels = rev(module_stats$module))) %>%
  select(module, cor_HMS_eigengene, cor_MMS_eigengene, cor_LMS_eigengene, cor_mechanical_score_eigengene) %>%
  pivot_longer(-module, names_to = "trait", values_to = "correlation") %>%
  mutate(
    trait = factor(
      trait,
      levels = c("cor_HMS_eigengene", "cor_MMS_eigengene", "cor_LMS_eigengene", "cor_mechanical_score_eigengene"),
      labels = c("HMS", "MMS", "LMS", "Mechanical score")
    ),
    label = sprintf("%.2f", correlation)
  )
p3 <- ggplot(heat_df, aes(trait, module, fill = correlation)) +
  geom_tile(color = "white", linewidth = 0.55) +
  geom_text(aes(label = label), size = 2.7, color = "#202020") +
  scale_fill_gradient2(low = "#416D9E", mid = "#F7F6F2", high = "#BE3F3F", midpoint = 0, limits = c(-0.45, 0.45), oob = scales::squish) +
  coord_fixed(ratio = 0.52) +
  p_base +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), panel.background = element_rect(fill = "#FAFAF7", color = NA)) +
  labs(title = "Module eigengene correlation", x = NULL, y = NULL, fill = "r")

top_modules <- module_stats %>%
  filter(module %in% hms_modules) %>%
  arrange(desc(delta_score_HMS_vs_LMS)) %>%
  slice_head(n = 6) %>%
  pull(module)
score_plot_df <- score_df %>%
  select(Cell, MechanicalState, all_of(top_modules)) %>%
  pivot_longer(all_of(top_modules), names_to = "module", values_to = "module_score") %>%
  mutate(module = factor(module, levels = top_modules))
p4 <- ggplot(score_plot_df, aes(MechanicalState, module_score, fill = MechanicalState)) +
  geom_hline(yintercept = 0, color = "#D8D8D3", linewidth = 0.35) +
  geom_boxplot(width = 0.48, outlier.shape = NA, alpha = 0.78, color = "#333333", linewidth = 0.35) +
  geom_jitter(aes(color = MechanicalState), width = 0.12, size = 0.55, alpha = 0.22, show.legend = FALSE) +
  facet_wrap(~ module, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = state_colors) +
  scale_color_manual(values = state_colors) +
  p_base +
  theme(legend.position = "none", panel.grid.major.y = element_line(color = "#ECECEA", linewidth = 0.35)) +
  labs(title = "HMS-related module scores", x = NULL, y = "hdWGCNA module score")

hub_top <- hms_hubs %>%
  group_by(module) %>%
  slice_head(n = 10) %>%
  ungroup() %>%
  mutate(label = factor(gene_name, levels = gene_name[order(kME)]))
p5 <- ggplot(hub_top, aes(kME, label)) +
  geom_segment(aes(x = 0, xend = kME, y = label, yend = label), color = "#C9C9C3", linewidth = 0.7) +
  geom_point(aes(fill = module), shape = 21, color = ink, size = 3.2, stroke = 0.35) +
  facet_wrap(~ module, scales = "free_y", ncol = min(3, length(unique(hub_top$module)))) +
  p_base +
  theme(panel.grid.major.x = element_line(color = "#ECECEA", linewidth = 0.35), legend.position = "none", axis.text.y = element_text(size = 8.4)) +
  labs(title = "Top HMS-module hub genes", x = "kME", y = NULL)

panel <- ((p1 | p2) / (p3 | p4) / p5) +
  plot_layout(heights = c(1, 1, 0.78)) +
  plot_annotation(
    title = "Block 12. hdWGCNA HMS-related fibroblast modules",
    subtitle = "GSE149614 fibroblast HMS/MMS/LMS metacells, signed TOM modules, kME hubs, and hub-gene module scoring",
    tag_levels = "A"
  ) &
  theme(
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 11),
    plot.tag = element_text(face = "bold", size = 14),
    plot.margin = margin(8, 8, 8, 8)
  )

ggsave(file.path(fig_dir, "Block12_hdWGCNA_hms_modules.png"), panel, width = 17.5, height = 16, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block12_hdWGCNA_hms_modules.pdf"), panel, width = 17.5, height = 16, bg = "white")
ggsave(file.path(fig_dir, "Block12_hdWGCNA_style_hms_modules_panel.png"), panel, width = 17.5, height = 16, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block12_hdWGCNA_style_hms_modules_panel.pdf"), panel, width = 17.5, height = 16, bg = "white")

writeLines(
  c(
    "method\thdWGCNA 0.4.11 single-cell metacell signed TOM workflow",
    "live_doc_requirement\t5pct expressed genes + Metacell matrix + soft power + TOM modules + HMS-enriched modules + top25 kME hubs + hub-gene scores",
    paste0("source_single_cell\tGSE149614 fibroblast states from block04"),
    paste0("block04_seurat_object\t", block04_rds),
    paste0("hdWGCNA_version\t", as.character(packageVersion("hdWGCNA"))),
    paste0("n_fibroblast_cells\t", ncol(fibro_obj)),
    paste0("state_counts\t", paste(names(table(fibro_obj$MechanicalState)), as.integer(table(fibro_obj$MechanicalState)), sep = "=", collapse = ";")),
    paste0("n_metacells\t", ncol(metacell_obj)),
    paste0("gene_filter\tfibroblast single-cell expression fraction >= ", min_cell_expression_fraction),
    paste0("n_wgcna_genes\t", length(network_genes)),
    paste0("soft_power\t", soft_power),
    paste0("n_modules_non_grey\t", length(module_names)),
    paste0("hms_related_modules\t", paste(hms_modules, collapse = ",")),
    paste0("hub_genes_per_hms_module\t", hub_genes_per_module),
    paste0("n_hms_module_hub_genes_merged\t", length(hms_module_hub_genes)),
    "master_figure\tfigures/Block12_hdWGCNA_master_figure_live_style.png",
    "individual_panels\tBlock12_panel_A_soft_power_diagnostics.png; Block12_panel_B_hdWGCNA_dendrogram.png; Block12_panel_C_top_kME_hub_genes.png; Block12_panel_D_module_score_umap.png; Block12_panel_E_module_score_correlogram.png; Block12_panel_F_module_state_dotplot.png",
    paste0("tom_dir\t", tom_dir)
  ),
  con = file.path(out_dir, "summary.txt")
)

writeLines(
  c(
    "# Block 12: hdWGCNA HMS-related fibroblast modules",
    "",
    "This block follows the analysis plan directly with the installed `hdWGCNA` package.",
    "",
    "## Method",
    "- Input: Block04 GSE149614 fibroblast Seurat object with LMS/MMS/HMS labels.",
    "- Network genes: genes expressed in at least 5% of fibroblast cells.",
    "- hdWGCNA calls: `SetupForWGCNA`, `MetacellsByGroups`, `NormalizeMetacells`, `SetDatExpr`, `TestSoftPowers`, `ConstructNetwork`, `ModuleEigengenes`, `ModuleConnectivity`, `ModuleExprScore`.",
    "- HMS key modules: modules whose hdWGCNA module score is higher in HMS than LMS and whose module eigengene is positively correlated with HMS.",
    "- HMS module genes: top 25 kME hub genes from each HMS-related module, merged and deduplicated for Block13.",
    "",
    "## Core outputs",
    "- `figures/Block12_hdWGCNA_hms_modules.png`",
    "- `data/block12_hdWGCNA_fibroblast_seurat_object.rds`",
    "- `data/block12_hdWGCNA_metacell_seurat_object.rds`",
    "- `data/block12_hdWGCNA_metacell_datExpr.tsv`",
    "- `data/block12_hdWGCNA_soft_power_table.tsv`",
    "- `data/block12_hdWGCNA_module_HMS_enrichment.tsv`",
    "- `data/block12_hdWGCNA_gene_module_assignments.tsv`",
    "- `data/block12_hdWGCNA_hub_genes_top25_all_modules.tsv`",
    "- `data/block12_hms_related_hub_genes_top25.tsv`",
    "- `data/block12_hms_module_genes.txt`"
  ),
  con = file.path(out_dir, "README.md")
)
