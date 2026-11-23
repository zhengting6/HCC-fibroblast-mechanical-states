#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(Seurat)
  library(scMetabolism)
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(Matrix)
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

project_root <- Sys.getenv("LIHC_PROJECT_ROOT", unset = NA_character_)
if (is.na(project_root) || !nzchar(project_root)) {
  project_root <- find_project_root()
}
project_root <- normalizePath(project_root, mustWork = TRUE)
setwd(project_root)

out_dir <- file.path(project_root, "results", "block07_scmetabolism_fibroblast_states")
fig_dir <- file.path(out_dir, "figures")
data_dir <- file.path(out_dir, "data")
code_dir <- file.path(out_dir, "code")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(code_dir, recursive = TRUE, showWarnings = FALSE)

state_order <- c("LMS", "MMS", "HMS")
state_palette <- c("LMS" = "#4C78A8", "MMS" = "#B8B8B8", "HMS" = "#D64F4F")

p_to_stars <- function(p) {
  if (is.na(p)) return("ns")
  if (p < 1e-4) return("****")
  if (p < 1e-3) return("***")
  if (p < 1e-2) return("**")
  if (p < 0.05) return("*")
  "ns"
}

message("Block07: scMetabolism analysis for Block04 fibroblast LMS/MMS/HMS states")

stale_files <- c(
  "block07_metabolic_pathway_scores.tsv",
  "block07_state_metabolic_scores.tsv"
)
unlink(file.path(data_dir, stale_files), force = TRUE)

key_rds <- file.path(project_root, "results", "block04_key_cell_state_partition", "data", "block04_key_cell_seurat_with_states.rds")
state_tsv <- file.path(project_root, "results", "block04_key_cell_state_partition", "data", "block04_key_cell_scores_with_states.tsv.gz")
if (!file.exists(key_rds)) {
  stop("Missing Block04 key-cell Seurat object: ", key_rds)
}
if (!file.exists(state_tsv)) {
  stop("Missing Block04 key-cell state table: ", state_tsv)
}

key_obj <- readRDS(key_rds)
state_df <- fread(state_tsv)
if (!"Cell" %in% names(state_df)) {
  stop("Block04 state table must contain a Cell column.")
}
state_df <- as.data.frame(state_df)
rownames(state_df) <- state_df$Cell

common_cells <- intersect(colnames(key_obj), state_df$Cell)
if (length(common_cells) == 0) {
  stop("No overlapping cells between Block04 Seurat object and state table.")
}
key_obj <- subset(key_obj, cells = common_cells)
state_df <- state_df[colnames(key_obj), , drop = FALSE]

key_obj$MechanicalState <- factor(state_df$MechanicalState, levels = state_order)
key_obj$MechanicalScoring <- state_df$Scoring
key_obj$site <- state_df$site
key_obj$disease_group <- state_df$disease_group
key_obj$celltype <- state_df$celltype

message("Key cell type: Fibroblast")
message("Cells retained: ", ncol(key_obj))
print(table(key_obj$MechanicalState))

counts <- GetAssayData(key_obj, assay = "RNA", layer = "counts")
counts <- counts[Matrix::rowSums(counts) > 0, , drop = FALSE]
meta <- key_obj@meta.data
meta <- meta[colnames(counts), , drop = FALSE]

old_assay_version <- getOption("Seurat.object.assay.version")
options(Seurat.object.assay.version = "v3")
metab_obj <- CreateSeuratObject(counts = counts, meta.data = meta, assay = "RNA")
options(Seurat.object.assay.version = old_assay_version)

metabolism_method <- "AUCell"
metabolism_type <- "KEGG"
message("Running scMetabolism::sc.metabolism.Seurat(method='", metabolism_method, "', metabolism.type='", metabolism_type, "')")
metab_obj <- sc.metabolism.Seurat(
  obj = metab_obj,
  method = metabolism_method,
  imputation = FALSE,
  ncores = 1,
  metabolism.type = metabolism_type
)

score_mat <- metab_obj@assays$METABOLISM$score
score_mat <- as.matrix(score_mat)
score_df <- as.data.frame(t(score_mat), check.names = FALSE)
score_df$Cell <- rownames(score_df)
score_df <- cbind(state_df[score_df$Cell, , drop = FALSE], score_df[, setdiff(colnames(score_df), "Cell"), drop = FALSE])
score_df$MechanicalState <- factor(score_df$MechanicalState, levels = state_order)

write.table(
  score_df,
  file.path(data_dir, "block07_scmetabolism_scores_by_cell.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

pathway_names <- setdiff(colnames(score_df), colnames(state_df))
long_df <- rbindlist(lapply(pathway_names, function(pathway) {
  data.table(
    Cell = score_df$Cell,
    site = score_df$site,
    disease_group = score_df$disease_group,
    MechanicalState = score_df$MechanicalState,
    MechanicalScoring = score_df$Scoring,
    pathway = pathway,
    score = score_df[[pathway]]
  )
}))
long_df[, MechanicalState := factor(MechanicalState, levels = state_order)]

state_summary <- long_df[
  ,
  .(
    n_cells = .N,
    median_score = median(score, na.rm = TRUE),
    mean_score = mean(score, na.rm = TRUE)
  ),
  by = .(MechanicalState, pathway)
]

pathway_tests <- long_df[
  ,
  {
    kw <- kruskal.test(score ~ MechanicalState)
    med <- tapply(score, MechanicalState, median, na.rm = TRUE)
    wm <- wilcox.test(score[MechanicalState == "HMS"], score[MechanicalState == "LMS"])
    .(
      p_kruskal = kw$p.value,
      p_HMS_vs_LMS = wm$p.value,
      median_LMS = unname(med["LMS"]),
      median_MMS = unname(med["MMS"]),
      median_HMS = unname(med["HMS"]),
      delta_HMS_LMS = unname(med["HMS"] - med["LMS"])
    )
  },
  by = pathway
]
pathway_tests[, FDR_kruskal := p.adjust(p_kruskal, method = "BH")]
pathway_tests[, FDR_HMS_vs_LMS := p.adjust(p_HMS_vs_LMS, method = "BH")]
pathway_tests[, abs_delta_HMS_LMS := abs(delta_HMS_LMS)]
setorder(pathway_tests, FDR_kruskal, -abs_delta_HMS_LMS)

write.table(
  state_summary,
  file.path(data_dir, "block07_state_pathway_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  pathway_tests,
  file.path(data_dir, "block07_pathway_state_tests.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

top_pathways <- head(pathway_tests$pathway, 20)
write.table(
  data.frame(pathway = top_pathways),
  file.path(data_dir, "block07_top20_pathways.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

focus_patterns <- c(
  "glycol", "citrate", "tricarboxylic", "oxidative", "pentose",
  "fatty", "cholesterol", "glutathione", "pyruvate", "purine",
  "pyrimidine", "amino", "arginine", "proline"
)
focus_hits <- pathway_tests$pathway[grepl(paste(focus_patterns, collapse = "|"), tolower(pathway_tests$pathway))]
focus_hits <- unique(c(head(focus_hits, 9), top_pathways[seq_len(min(6, length(top_pathways)))]))
focus_hits <- focus_hits[!is.na(focus_hits)]
focus_hits <- unique(focus_hits)[seq_len(min(12, length(unique(focus_hits))))]
write.table(
  data.frame(pathway = focus_hits),
  file.path(data_dir, "block07_focus_pathways.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

if (!all(c("UMAP_1", "UMAP_2") %in% colnames(state_df))) {
  if ("umap" %in% Reductions(key_obj)) {
    emb <- as.data.frame(Embeddings(key_obj, "umap"))
    colnames(emb)[1:2] <- c("UMAP_1", "UMAP_2")
    state_df$UMAP_1 <- emb[state_df$Cell, "UMAP_1"]
    state_df$UMAP_2 <- emb[state_df$Cell, "UMAP_2"]
  } else {
    stop("No UMAP coordinates available from Block04 state table or Seurat reduction.")
  }
}
umap <- state_df[, c("Cell", "UMAP_1", "UMAP_2", "MechanicalState"), drop = FALSE]
score_only <- score_df[, c("Cell", pathway_names), drop = FALSE]
umap <- merge(umap, score_only, by = "Cell", all.x = TRUE, sort = FALSE)
umap$MechanicalState <- factor(umap$MechanicalState, levels = state_order)
umap_x <- stats::quantile(umap$UMAP_1, probs = c(0.005, 0.995), na.rm = TRUE)
umap_y <- stats::quantile(umap$UMAP_2, probs = c(0.005, 0.995), na.rm = TRUE)
top_umap_pathway <- pathway_tests$pathway[1]

dot_df <- as.data.frame(state_summary[state_summary$pathway %in% top_pathways, ])
dot_df <- dot_df %>%
  group_by(pathway) %>%
  mutate(
    scaled_mean = if (max(mean_score) > min(mean_score)) {
      (mean_score - min(mean_score)) / (max(mean_score) - min(mean_score))
    } else {
      0
    }
  ) %>%
  ungroup()
dot_df$MechanicalState <- factor(dot_df$MechanicalState, levels = state_order)
dot_df$pathway <- factor(dot_df$pathway, levels = rev(top_pathways))

heat_df <- as.data.frame(state_summary[state_summary$pathway %in% head(pathway_tests$pathway, 30), ])
heat_df <- heat_df %>%
  group_by(pathway) %>%
  mutate(z_mean = as.numeric(scale(mean_score))) %>%
  ungroup()
heat_df$z_mean[is.na(heat_df$z_mean)] <- 0
heat_df$MechanicalState <- factor(heat_df$MechanicalState, levels = state_order)
heat_df$pathway <- factor(heat_df$pathway, levels = rev(unique(head(pathway_tests$pathway, 30))))

bar_df <- as.data.frame(pathway_tests[order(-delta_HMS_LMS)][1:min(15, .N)])
bar_df$pathway <- factor(bar_df$pathway, levels = rev(bar_df$pathway))

focus_long <- as.data.frame(long_df[pathway %in% focus_hits])
focus_long$MechanicalState <- factor(focus_long$MechanicalState, levels = state_order)
focus_long$pathway <- factor(focus_long$pathway, levels = focus_hits)
focus_ann <- as.data.table(focus_long)[
  ,
  {
    score_span <- diff(range(score, na.rm = TRUE))
    if (!is.finite(score_span) || score_span == 0) score_span <- max(abs(score), na.rm = TRUE)
    if (!is.finite(score_span) || score_span == 0) score_span <- 1
    .(y = max(score, na.rm = TRUE) + 0.09 * score_span, tick = 0.03 * score_span)
  },
  by = pathway
]
focus_ann <- merge(
  focus_ann,
  pathway_tests[, .(pathway, label = vapply(FDR_HMS_vs_LMS, p_to_stars, character(1)))],
  by = "pathway",
  all.x = TRUE,
  sort = FALSE
)
focus_ann$pathway <- factor(focus_ann$pathway, levels = focus_hits)
focus_ann[, `:=`(x = 1, xend = 3)]

p_state_umap <- ggplot(umap, aes(UMAP_1, UMAP_2, color = MechanicalState)) +
  geom_point(size = 0.85, alpha = 0.9) +
  coord_cartesian(xlim = umap_x, ylim = umap_y) +
  scale_color_manual(values = state_palette, drop = FALSE) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  ) +
  labs(title = "Fibroblast LMS/MMS/HMS states", x = "UMAP 1", y = "UMAP 2", color = "State")

p_top_umap <- ggplot(umap, aes(UMAP_1, UMAP_2, color = .data[[top_umap_pathway]])) +
  geom_point(size = 0.85, alpha = 0.9) +
  coord_cartesian(xlim = umap_x, ylim = umap_y) +
  scale_color_gradient(low = "#3B4CC0", high = "#D73027") +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold")) +
  labs(title = paste0("Top pathway on UMAP: ", top_umap_pathway), x = "UMAP 1", y = "UMAP 2", color = "Score")

p_dot <- ggplot(dot_df, aes(MechanicalState, pathway)) +
  geom_point(aes(size = scaled_mean + 0.05, color = scaled_mean), alpha = 0.95) +
  scale_size(range = c(2, 8), guide = guide_legend(title = "Scaled mean")) +
  scale_color_gradient(low = "#4C78A8", high = "#D64F4F", name = "Scaled mean") +
  theme_bw(base_size = 10.5) +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1),
    axis.text.y = element_text(size = 8.5),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  ) +
  labs(title = "Top differential KEGG metabolic pathways", x = NULL, y = NULL)

# 严谨三组统计：facet 标题加 KW p；3 对 pairwise Wilcoxon brackets
suppressPackageStartupMessages(library(ggpubr))
kw_per_path <- do.call(rbind, lapply(split(focus_long, focus_long$pathway), function(d) {
  data.frame(pathway = unique(d$pathway),
             kw_p = kruskal.test(d$score ~ d$MechanicalState)$p.value)
}))
kw_per_path$kw_lab <- sprintf("%s\n(KW p = %s)", kw_per_path$pathway,
                              ifelse(kw_per_path$kw_p < 0.001,
                                     formatC(kw_per_path$kw_p, format="e", digits=2),
                                     sprintf("%.3f", kw_per_path$kw_p)))
path_to_lab <- setNames(kw_per_path$kw_lab, kw_per_path$pathway)
focus_long$pathway_facet <- factor(path_to_lab[as.character(focus_long$pathway)],
                                   levels = path_to_lab[unique(as.character(focus_long$pathway))])

p_box <- ggplot(focus_long, aes(MechanicalState, score, fill = MechanicalState)) +
  geom_violin(scale = "width", trim = TRUE, color = NA, alpha = 0.88) +
  geom_boxplot(width = 0.16, outlier.size = 0.15, alpha = 0.9) +
  ggpubr::stat_compare_means(
    comparisons = list(c("LMS","MMS"), c("MMS","HMS"), c("LMS","HMS")),
    method = "wilcox.test", label = "p.signif",
    size = 2.6, tip.length = 0.012, bracket.size = 0.3, vjust = 0.5,
    symnum.args = list(
      cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1),
      symbols = c("****","***","**","*","ns")
    )
  ) +
  scale_fill_manual(values = state_palette, drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.32))) +
  facet_wrap(~ pathway_facet, scales = "free_y", ncol = 3) +
  coord_cartesian(clip = "off") +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1),
    panel.grid.minor = element_blank(),
    legend.position = "none",
    strip.text = element_text(face = "bold", size = 7.4),
    plot.title = element_text(face = "bold")
  ) +
  labs(title = "Selected metabolic programs across fibroblast states (pairwise Wilcoxon brackets; KW p in facet title)",
       x = NULL, y = "scMetabolism score")

p_heat <- ggplot(heat_df, aes(MechanicalState, pathway, fill = z_mean)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_gradient2(low = "#4C78A8", mid = "white", high = "#D64F4F", midpoint = 0, name = "Row z") +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1),
    axis.text.y = element_text(size = 7.5),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold")
  ) +
  labs(title = "State-level metabolic activity heatmap", x = NULL, y = NULL)

p_bar <- ggplot(bar_df, aes(delta_HMS_LMS, pathway, fill = delta_HMS_LMS)) +
  geom_col(width = 0.72) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.35) +
  scale_fill_gradient2(low = "#4C78A8", mid = "white", high = "#D64F4F", midpoint = 0, guide = "none") +
  theme_bw(base_size = 10) +
  theme(
    axis.text.y = element_text(size = 8),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  ) +
  labs(title = "HMS-enriched pathways", x = "Median score: HMS - LMS", y = NULL)

save_plot <- function(plot, name, width, height) {
  ggsave(file.path(fig_dir, paste0(name, ".png")), plot, width = width, height = height, dpi = 320, bg = "white")
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), plot, width = width, height = height, bg = "white")
}

save_plot(p_state_umap, "Block07_A_fibroblast_states_umap", 6.2, 4.6)
save_plot(p_top_umap, "Block07_B_top_metabolic_pathway_umap", 6.2, 4.6)
save_plot(p_dot, "Block07_C_top_pathway_dotplot", 6.8, 7.2)
save_plot(p_box, "Block07_D_focus_pathway_state_violin", 10.5, 8.2)
save_plot(p_heat, "Block07_E_state_pathway_heatmap", 6.8, 8.4)
save_plot(p_bar, "Block07_F_HMS_enriched_pathways", 6.8, 5.4)

panel <- (p_state_umap | p_top_umap) / (p_dot | p_heat) / (p_box | p_bar) +
  plot_layout(heights = c(0.72, 1.05, 1.2), widths = c(1, 1)) +
  plot_annotation(
    title = "Block 07. scMetabolism analysis across fibroblast mechanical states",
    subtitle = paste0(
      "Key cell: Fibroblast | n = ", ncol(key_obj),
      " | Method: scMetabolism ", metabolism_method,
      " | Signatures: ", metabolism_type
    ),
    tag_levels = "A"
  ) &
  theme(
    plot.title = element_text(face = "bold", size = 16),
    plot.subtitle = element_text(size = 11),
    plot.tag = element_text(face = "bold", size = 16),
    plot.margin = margin(8, 8, 8, 8)
  )

ggsave(file.path(fig_dir, "Block07_scMetabolism_fibroblast_states_master_figure.png"), panel, width = 17, height = 19, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block07_scMetabolism_fibroblast_states_master_figure.pdf"), panel, width = 17, height = 19, bg = "white")

summary_lines <- c(
  "Block07 scMetabolism analysis",
  "==============================",
  paste0("key_cell_type\tFibroblast"),
  paste0("n_cells\t", ncol(key_obj)),
  paste0("n_genes_used\t", nrow(counts)),
  paste0("state_counts\t", paste(names(table(key_obj$MechanicalState)), as.integer(table(key_obj$MechanicalState)), sep = "=", collapse = "; ")),
  paste0("method\tscMetabolism::sc.metabolism.Seurat"),
  paste0("scmetabolism_method\t", metabolism_method),
  paste0("metabolism_type\t", metabolism_type),
  paste0("n_pathways\t", length(pathway_names)),
  paste0("top_pathway\t", pathway_tests$pathway[1]),
  paste0("top_pathway_FDR_kruskal\t", signif(pathway_tests$FDR_kruskal[1], 4)),
  paste0("top_pathway_delta_HMS_LMS\t", signif(pathway_tests$delta_HMS_LMS[1], 4)),
  "",
  paste0("master_figure\t", file.path(fig_dir, "Block07_scMetabolism_fibroblast_states_master_figure.png")),
  paste0("individual_panels\t", paste(c(
    "figures/Block07_A_fibroblast_states_umap.png",
    "figures/Block07_B_top_metabolic_pathway_umap.png",
    "figures/Block07_C_top_pathway_dotplot.png",
    "figures/Block07_D_focus_pathway_state_violin.png",
    "figures/Block07_E_state_pathway_heatmap.png",
    "figures/Block07_F_HMS_enriched_pathways.png"
  ), collapse = "; "))
)
writeLines(summary_lines, file.path(out_dir, "summary.txt"))

writeLines(
  c(
    "# Block 07: scMetabolism analysis",
    "",
    "This block follows the analysis plan by applying scMetabolism to the Block04 key fibroblast cells partitioned into LMS/MMS/HMS states.",
    "",
    "## Method",
    "- Input: `results/block04_key_cell_state_partition/data/block04_key_cell_seurat_with_states.rds`.",
    "- Key cell: Fibroblast.",
    "- States: LMS, MMS, HMS from Block04 quartile partition.",
    "- Package call: `scMetabolism::sc.metabolism.Seurat(method = \"AUCell\", metabolism.type = \"KEGG\")`.",
    "",
    "## Main outputs",
    "- `figures/Block07_scMetabolism_fibroblast_states_master_figure.png`",
    "- `figures/Block07_A_fibroblast_states_umap.png`",
    "- `figures/Block07_B_top_metabolic_pathway_umap.png`",
    "- `figures/Block07_C_top_pathway_dotplot.png`",
    "- `figures/Block07_D_focus_pathway_state_violin.png`",
    "- `figures/Block07_E_state_pathway_heatmap.png`",
    "- `figures/Block07_F_HMS_enriched_pathways.png`",
    "- `data/block07_scmetabolism_scores_by_cell.tsv`",
    "- `data/block07_state_pathway_summary.tsv`",
    "- `data/block07_pathway_state_tests.tsv`",
    "- `data/block07_top20_pathways.tsv`",
    "- `data/block07_focus_pathways.tsv`"
  ),
  con = file.path(out_dir, "README.md")
)

cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
script_path <- if (length(file_arg) > 0) sub("^--file=", "", file_arg[1]) else ""
if (nzchar(script_path) && file.exists(script_path)) {
  script_path <- normalizePath(script_path, mustWork = TRUE)
  script_target <- normalizePath(file.path(code_dir, "run_block07_scmetabolism_fibroblast_states.R"), mustWork = FALSE)
  if (!identical(script_path, script_target)) {
    file.copy(script_path, script_target, overwrite = TRUE)
  }
}

message("Block07 completed.")
message(file.path(fig_dir, "Block07_scMetabolism_fibroblast_states_master_figure.png"))
