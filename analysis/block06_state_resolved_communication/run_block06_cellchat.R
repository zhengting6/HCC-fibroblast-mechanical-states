#!/usr/bin/env Rscript
# Block06: CellChat communication analysis for Fibroblast HMS/MMS/LMS states.

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(CellChat)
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

out_dir <- file.path(proj_dir, "results/block06_state_resolved_communication")
data_dir <- file.path(out_dir, "data")
fig_dir <- file.path(out_dir, "figures")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

block01_rds <- file.path(proj_dir, "results/block01_scrna_processing_annotation/data/block01_seurat_object.rds")
block04_states <- file.path(proj_dir, "results/block04_key_cell_state_partition/data/block04_key_cell_scores_with_states.tsv.gz")
if (!file.exists(block01_rds)) stop("Missing Block01 Seurat object.", call. = FALSE)
if (!file.exists(block04_states)) stop("Missing Block04 state table.", call. = FALSE)

max_per_group <- as.integer(Sys.getenv("BLOCK06_MAX_CELLS_PER_GROUP", "1500"))
if (is.na(max_per_group) || max_per_group < 100) max_per_group <- 1500

message("Reading Block01 and Block04 states...")
so <- readRDS(block01_rds)
DefaultAssay(so) <- "RNA"
states <- fread(block04_states)

meta <- as.data.table(so@meta.data, keep.rownames = "Cell")
meta[, comm_group := as.character(celltype)]
state_map <- states[, .(Cell, MechanicalState)]
meta <- merge(meta, state_map, by = "Cell", all.x = TRUE, sort = FALSE)
meta[!is.na(MechanicalState), comm_group := paste0("Fibroblast_", MechanicalState)]
meta[, comm_group := gsub("[^A-Za-z0-9_]+", "_", comm_group)]
meta[, comm_group := factor(comm_group)]

set.seed(20260508)
keep <- meta[, {
  n_keep <- min(.N, max_per_group)
  .SD[sample.int(.N, n_keep)]
}, by = comm_group]
keep_cells <- keep$Cell

data.input <- tryCatch(
  SeuratObject::GetAssayData(so, assay = "RNA", layer = "data"),
  error = function(e) SeuratObject::GetAssayData(so, assay = "RNA", slot = "data")
)
data.input <- data.input[, keep_cells, drop = FALSE]
meta.use <- as.data.frame(keep)
rownames(meta.use) <- meta.use$Cell
meta.use <- meta.use[colnames(data.input), , drop = FALSE]
meta.use$samples <- meta.use$sample
meta.use$comm_group <- droplevels(factor(meta.use$comm_group))

group_counts <- as.data.table(table(meta.use$comm_group))
setnames(group_counts, c("comm_group", "n_cells"))
fwrite(group_counts, file.path(data_dir, "block06_cellchat_group_counts.tsv"), sep = "\t")

message("Creating CellChat object...")
cellchat <- createCellChat(object = data.input, meta = meta.use, group.by = "comm_group")
cellchat@DB <- CellChatDB.human

message("Running CellChat pipeline...")
cellchat <- subsetData(cellchat)
future::plan("sequential")
cellchat <- identifyOverExpressedGenes(cellchat, do.fast = TRUE, min.cells = 10)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(
  cellchat,
  type = "truncatedMean",
  raw.use = TRUE,
  population.size = TRUE,
  nboot = 50,
  seed.use = 20260508
)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
saveRDS(cellchat, file.path(data_dir, "block06_cellchat_object.rds"))

edges <- subsetCommunication(cellchat)
edges_dt <- as.data.table(edges)
fwrite(edges_dt, file.path(data_dir, "block06_cellchat_interactions.tsv"), sep = "\t")

pathways <- subsetCommunication(cellchat, slot.name = "netP")
path_dt <- as.data.table(pathways)
fwrite(path_dt, file.path(data_dir, "block06_cellchat_pathway_interactions.tsv"), sep = "\t")

fib_state_levels <- c("Fibroblast_LMS", "Fibroblast_MMS", "Fibroblast_HMS")
state_edges <- edges_dt[
  (source %in% fib_state_levels & !target %in% fib_state_levels) |
    (target %in% fib_state_levels & !source %in% fib_state_levels)
]
fwrite(state_edges, file.path(data_dir, "block06_fibroblast_state_interactions.tsv"), sep = "\t")

edge_summary <- edges_dt[, .(
  n_interactions = .N,
  sum_prob = sum(prob, na.rm = TRUE),
  mean_prob = mean(prob, na.rm = TRUE)
), by = .(source, target)][order(-sum_prob)]
fwrite(edge_summary, file.path(data_dir, "block06_cellchat_edge_summary.tsv"), sep = "\t")

path_summary <- path_dt[, .(
  n_interactions = .N,
  sum_prob = sum(prob, na.rm = TRUE),
  mean_prob = mean(prob, na.rm = TRUE)
), by = pathway_name][order(-sum_prob)]
fwrite(path_summary, file.path(data_dir, "block06_cellchat_pathway_summary.tsv"), sep = "\t")

fib_outgoing_pathways <- path_dt[
  source %in% fib_state_levels & !target %in% fib_state_levels,
  .(
    n_receivers = uniqueN(target),
    n_interactions = .N,
    outgoing_prob = sum(prob, na.rm = TRUE)
  ),
  by = .(source, pathway_name)
]
fwrite(fib_outgoing_pathways, file.path(data_dir, "block06_fibroblast_state_outgoing_pathways.tsv"), sep = "\t")

net_count <- as.data.table(cellchat@net$count, keep.rownames = "source")
net_count_long <- melt(net_count, id.vars = "source", variable.name = "target", value.name = "n_interactions")
fwrite(net_count_long, file.path(data_dir, "block06_cellchat_net_count_matrix_long.tsv"), sep = "\t")

net_weight <- as.data.table(cellchat@net$weight, keep.rownames = "source")
net_weight_long <- melt(net_weight, id.vars = "source", variable.name = "target", value.name = "weight")
fwrite(net_weight_long, file.path(data_dir, "block06_cellchat_net_weight_matrix_long.tsv"), sep = "\t")

top_edges <- head(edge_summary, 30)
p_edges <- ggplot(top_edges, aes(sum_prob, reorder(paste(source, target, sep = " -> "), sum_prob), color = n_interactions)) +
  geom_point(size = 2.4) +
  scale_color_viridis_c(option = "plasma") +
  theme_classic(base_size = 10) +
  labs(title = "Top CellChat group-pair communication", x = "Sum communication probability", y = NULL, color = "Count")

state_top <- head(state_edges[order(-prob)], 18)
state_top[, source_state := sub("^Fibroblast_", "", source)]
state_top[, target_short := gsub("_", "/", target)]
state_top[, lr_pair := paste(ligand, receptor, sep = "-")]
state_top[, display_label := paste0(source_state, " -> ", target_short, "\n", lr_pair)]
state_top[, display_label := factor(display_label, levels = rev(display_label))]
p_state <- ggplot(state_top, aes(prob, display_label)) +
  geom_segment(aes(x = 0, xend = prob, yend = display_label), color = "#D8DDE3", linewidth = 0.45) +
  geom_point(aes(color = pathway_name), size = 2.1) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.06))) +
  theme_minimal(base_size = 9) +
  theme(
    legend.position = "none",
    axis.text.y = element_text(size = 7.2, lineheight = 0.86, color = "#222222"),
    axis.title.y = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 11),
    plot.margin = margin(8, 8, 8, 8)
  ) +
  labs(title = "Top Fibroblast-state ligand-receptor pairs", x = "CellChat probability")

path_plot <- head(path_summary, 20)
p_path <- ggplot(path_plot, aes(sum_prob, reorder(pathway_name, sum_prob))) +
  geom_col(fill = "#5B8C85") +
  theme_classic(base_size = 10) +
  labs(title = "Top CellChat signaling pathways", x = "Sum probability", y = NULL)

outgoing_rank <- fib_outgoing_pathways[
  ,
  .(total_outgoing_prob = sum(outgoing_prob, na.rm = TRUE)),
  by = pathway_name
][order(-total_outgoing_prob)]
top_outgoing_pathways <- outgoing_rank$pathway_name[1:min(18, nrow(outgoing_rank))]
outgoing_grid <- CJ(source = fib_state_levels, pathway_name = top_outgoing_pathways)
outgoing_heat <- merge(outgoing_grid, fib_outgoing_pathways, by = c("source", "pathway_name"), all.x = TRUE)
outgoing_heat[is.na(outgoing_prob), outgoing_prob := 0]
outgoing_heat[is.na(n_receivers), n_receivers := 0]
outgoing_heat[is.na(n_interactions), n_interactions := 0]
outgoing_heat[, state := sub("^Fibroblast_", "", source)]
outgoing_heat[, display_value := log10(outgoing_prob + 1e-4)]
outgoing_heat[, label := ifelse(outgoing_prob >= 0.002, sprintf("%.1f", outgoing_prob * 1000), "")]
outgoing_heat[, state := factor(state, levels = c("LMS", "MMS", "HMS"))]
outgoing_heat[, pathway_name := factor(pathway_name, levels = rev(top_outgoing_pathways))]

p_outgoing <- ggplot(outgoing_heat, aes(state, pathway_name, fill = display_value)) +
  geom_tile(color = "white", linewidth = 0.55) +
  geom_text(aes(label = label), size = 2.4, color = "#222222") +
  scale_fill_gradient(
    low = "#F3F7FB",
    high = "#B53A3A",
    name = "log10(prob + 1e-4)"
  ) +
  scale_x_discrete(position = "top") +
  theme_minimal(base_size = 9.5) +
  theme(
    axis.text.x = element_text(face = "bold", size = 10),
    axis.text.y = element_text(size = 8.2, color = "#222222"),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 8),
    plot.title = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 8.5, color = "#555555"),
    plot.margin = margin(8, 8, 8, 8)
  ) +
  labs(
    title = "Fibroblast-state outgoing pathways",
    subtitle = "Top 18 pathways; tile labels show probability x1000"
  )

p_heat <- ggplot(net_weight_long, aes(target, source, fill = weight)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_viridis_c(option = "magma") +
  theme_classic(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Aggregated CellChat communication weight", x = "Receiver", y = "Sender", fill = "Weight")

panel <- (p_heat | p_edges) / (p_path | p_state) / p_outgoing +
  plot_layout(heights = c(1, 1.08, 1.05), widths = c(1, 1)) +
  plot_annotation(
    title = "Block 06. CellChat state-resolved communication",
    subtitle = paste0("Fibroblast LMS/MMS/HMS states vs non-fibroblast Block01 cell types; max ", max_per_group, " cells per group"),
    tag_levels = "A"
  ) &
  theme(plot.tag = element_text(face = "bold", size = 14))

ggsave(file.path(fig_dir, "Block06_state_resolved_communication_master_figure.png"), panel, width = 16, height = 15, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "Block06_state_resolved_communication_master_figure.pdf"), panel, width = 16, height = 15, bg = "white")

single_plots <- list(
  A_weight_heatmap = p_heat,
  B_top_edges = p_edges,
  C_pathways = p_path,
  D_fibroblast_state_lr = p_state,
  E_fibroblast_state_outgoing_pathway_heatmap = p_outgoing
)
for (nm in names(single_plots)) {
  if (nm == "D_fibroblast_state_lr") {
    w <- 6.6
    h <- 6.8
  } else if (nm == "E_fibroblast_state_outgoing_pathway_heatmap") {
    w <- 5.4
    h <- 6.4
  } else {
    w <- 8
    h <- 6
  }
  ggsave(file.path(fig_dir, paste0("Block06_", nm, ".png")), single_plots[[nm]], width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(fig_dir, paste0("Block06_", nm, ".pdf")), single_plots[[nm]], width = w, height = h, bg = "white")
}

sink(file.path(out_dir, "summary.txt"))
cat("block\t06_state_resolved_communication\n")
cat("required_method\tCellChat communication analysis between Fibroblast HMS/MMS/LMS states and other Block01 cell types\n")
cat("status\tcompleted\n")
cat("cellchat_version\t", as.character(packageVersion("CellChat")), "\n", sep = "")
cat("max_cells_per_group\t", max_per_group, "\n", sep = "")
cat("groups\t", paste(levels(meta.use$comm_group), collapse = ","), "\n", sep = "")
cat("n_cells_used\t", ncol(data.input), "\n", sep = "")
cat("n_cellchat_interactions\t", nrow(edges_dt), "\n", sep = "")
cat("n_fibroblast_state_interactions\t", nrow(state_edges), "\n", sep = "")
cat("n_fibroblast_state_outgoing_pathways\t", nrow(fib_outgoing_pathways), "\n", sep = "")
cat("master_figure\t", file.path(fig_dir, "Block06_state_resolved_communication_master_figure.png"), "\n", sep = "")
cat("individual_panels\tfigures/Block06_A_weight_heatmap.png; figures/Block06_B_top_edges.png; figures/Block06_C_pathways.png; figures/Block06_D_fibroblast_state_lr.png; figures/Block06_E_fibroblast_state_outgoing_pathway_heatmap.png\n")
sink()

writeLines(c(
  "# Block 06: CellChat State-Resolved Communication",
  "",
  "This block uses `CellChat`. Fibroblast cells are split into Fibroblast_LMS/Fibroblast_MMS/Fibroblast_HMS from Block04, and state-resolved outputs are restricted to interactions between those states and non-fibroblast Block01 cell types.",
  "",
  "Outputs:",
  "- data/block06_cellchat_object.rds",
  "- data/block06_cellchat_interactions.tsv",
  "- data/block06_fibroblast_state_interactions.tsv",
  "- data/block06_fibroblast_state_outgoing_pathways.tsv",
  "- data/block06_cellchat_pathway_summary.tsv",
  "- figures/Block06_state_resolved_communication_master_figure.png",
  "- figures/Block06_A_weight_heatmap.png",
  "- figures/Block06_B_top_edges.png",
  "- figures/Block06_C_pathways.png",
  "- figures/Block06_D_fibroblast_state_lr.png",
  "- figures/Block06_E_fibroblast_state_outgoing_pathway_heatmap.png"
), file.path(out_dir, "README.md"))

message("Block06 complete.")
