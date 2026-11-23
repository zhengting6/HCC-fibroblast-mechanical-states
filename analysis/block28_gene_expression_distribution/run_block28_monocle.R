#!/usr/bin/env Rscript
# Block28: Monocle expression of Block15 prognostic genes in HMS/MMS/LMS cells.

suppressPackageStartupMessages({
  library(monocle)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

proj_dir <- "."
setwd(proj_dir)

out_dir <- "results/block28_gene_expression_distribution"
fig_dir <- file.path(out_dir, "figures")
data_dir <- file.path(out_dir, "data")
monocle_dir <- file.path(out_dir, "monocle")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(monocle_dir, showWarnings = FALSE, recursive = TRUE)

gene_table <- read.delim(
  "results/block15_101_machine_learning/data/block15_final_model_features.tsv",
  stringsAsFactors = FALSE
)
PG <- as.character(gene_table$gene_symbol)

cds_path <- "results/block05_cytotrace_pseudotime/data/block05_monocle2_cds.rds"

state_colors <- c("HMS" = "#c51b29", "MMS" = "#2c7fb8", "LMS" = "#41ab5d")
gene_colors <- c("VEGFA" = "#b2182b", "LAMB1" = "#2166ac", "RAC1" = "#1b9e77", "PLOD1" = "#f4a261")

patch_igraph_for_monocle2 <- function() {
  igraph_ns <- asNamespace("igraph")
  if (!exists("graph.dfs", envir = igraph_ns, inherits = FALSE)) {
    return(invisible(FALSE))
  }
  old_graph_dfs <- get("graph.dfs", envir = igraph_ns)
  patched_graph_dfs <- function(
    graph,
    root,
    mode = c("out", "in", "all", "total"),
    unreachable = TRUE,
    order = TRUE,
    order.out = FALSE,
    father = FALSE,
    dist = FALSE,
    in.callback = NULL,
    out.callback = NULL,
    extra = NULL,
    rho = parent.frame(),
    neimode = NULL,
    ...
  ) {
    if (!is.null(neimode)) {
      mode <- neimode
    }
    res <- igraph::dfs(
      graph = graph,
      root = root,
      mode = mode,
      unreachable = unreachable,
      order = order,
      order.out = order.out,
      parent = father,
      dist = dist,
      in.callback = in.callback,
      out.callback = out.callback,
      extra = extra,
      rho = rho,
      ...
    )
    if (father && is.null(res$father) && !is.null(res$parent)) {
      res$father <- res$parent
    }
    res
  }
  environment(patched_graph_dfs) <- environment(old_graph_dfs)
  unlockBinding("graph.dfs", igraph_ns)
  assign("graph.dfs", patched_graph_dfs, envir = igraph_ns)
  lockBinding("graph.dfs", igraph_ns)
  if (exists("nei", envir = igraph_ns, inherits = FALSE) && exists(".nei", envir = igraph_ns, inherits = FALSE)) {
    patched_nei <- function(...) {
      igraph::.nei(...)
    }
    environment(patched_nei) <- igraph_ns
    unlockBinding("nei", igraph_ns)
    assign("nei", patched_nei, envir = igraph_ns)
    lockBinding("nei", igraph_ns)
  }
  invisible(TRUE)
}

patch_monocle2_extract_ordering <- function() {
  monocle_ns <- asNamespace("monocle")
  patched_extract <- function(cds, root_cell, verbose = TRUE) {
    dp <- cellPairwiseDistances(cds)
    dp_mst <- minSpanningTree(cds)
    curr_state <- 1
    states <- rep(1, ncol(dp))
    names(states) <- V(dp_mst)$name
    pseudotimes <- rep(0, ncol(dp))
    names(pseudotimes) <- V(dp_mst)$name
    parents <- rep(NA, ncol(dp))
    names(parents) <- V(dp_mst)$name
    mst_traversal <- igraph::dfs(
      dp_mst,
      root = root_cell,
      mode = "all",
      unreachable = FALSE,
      order = TRUE,
      parent = TRUE
    )
    mst_order <- as.numeric(mst_traversal$order)
    mst_parent <- as.numeric(mst_traversal$parent)
    for (i in seq_along(mst_order)) {
      curr_node <- mst_order[i]
      curr_node_name <- V(dp_mst)[curr_node]$name
      if (is.na(mst_parent[curr_node]) == FALSE) {
        parent_node <- mst_parent[curr_node]
        parent_node_name <- V(dp_mst)[parent_node]$name
        parent_node_pseudotime <- pseudotimes[parent_node_name]
        parent_node_state <- states[parent_node_name]
        curr_node_pseudotime <- parent_node_pseudotime + dp[curr_node_name, parent_node_name]
        if (degree(dp_mst, v = parent_node_name) > 2) {
          curr_state <- curr_state + 1
        }
      } else {
        parent_node_name <- NA
        curr_node_pseudotime <- 0
      }
      curr_node_state <- curr_state
      pseudotimes[curr_node_name] <- curr_node_pseudotime
      states[curr_node_name] <- curr_node_state
      parents[curr_node_name] <- parent_node_name
    }
    ordering_df <- data.frame(
      sample_name = names(states),
      cell_state = factor(states),
      pseudo_time = as.vector(pseudotimes),
      parent = parents
    )
    row.names(ordering_df) <- ordering_df$sample_name
    ordering_df
  }
  environment(patched_extract) <- monocle_ns
  unlockBinding("extract_ddrtree_ordering", monocle_ns)
  assign("extract_ddrtree_ordering", patched_extract, envir = monocle_ns)
  lockBinding("extract_ddrtree_ordering", monocle_ns)
  invisible(TRUE)
}

patch_monocle2_project2mst <- function() {
  monocle_ns <- asNamespace("monocle")
  patched_project2mst <- function(cds, Projection_Method) {
    dp_mst <- minSpanningTree(cds)
    Z <- reducedDimS(cds)
    Y <- reducedDimK(cds)
    cds <- findNearestPointOnMST(cds)
    closest_vertex <- cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex
    closest_vertex_names <- colnames(Y)[closest_vertex]
    closest_vertex_df <- as.matrix(closest_vertex)
    row.names(closest_vertex_df) <- row.names(closest_vertex)
    tip_leaves <- names(which(degree(dp_mst) == 1))
    if (!is.function(Projection_Method)) {
      P <- Y[, closest_vertex]
    } else {
      P <- matrix(rep(0, length(Z)), nrow = nrow(Z))
      for (i in seq_along(closest_vertex)) {
        neighbors <- names(igraph::neighbors(dp_mst, closest_vertex_names[i], mode = "all"))
        projection <- NULL
        distance <- NULL
        Z_i <- Z[, i]
        for (neighbor in neighbors) {
          if (closest_vertex_names[i] %in% tip_leaves) {
            tmp <- projPointOnLine(Z_i, Y[, c(closest_vertex_names[i], neighbor)])
          } else {
            tmp <- Projection_Method(Z_i, Y[, c(closest_vertex_names[i], neighbor)])
          }
          projection <- rbind(projection, tmp)
          distance <- c(distance, dist(rbind(Z_i, tmp)))
        }
        if (!is(projection, "matrix")) {
          projection <- as.matrix(projection)
        }
        P[, i] <- projection[which(distance == min(distance))[1], ]
      }
    }
    colnames(P) <- colnames(Z)
    dp <- as.matrix(dist(t(P)))
    min_dist <- min(dp[dp != 0])
    dp <- dp + min_dist
    diag(dp) <- 0
    cellPairwiseDistances(cds) <- dp
    gp <- graph.adjacency(dp, mode = "undirected", weighted = TRUE)
    dp_mst <- minimum.spanning.tree(gp)
    cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_tree <- dp_mst
    cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_dist <- P
    cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex <- closest_vertex_df
    cds
  }
  environment(patched_project2mst) <- monocle_ns
  unlockBinding("project2MST", monocle_ns)
  assign("project2MST", patched_project2mst, envir = monocle_ns)
  lockBinding("project2MST", monocle_ns)
  invisible(TRUE)
}

patch_igraph_for_monocle2()
patch_monocle2_extract_ordering()
patch_monocle2_project2mst()

cat("Block28 Monocle analysis\n")
cat("Block15 prognostic genes:", paste(PG, collapse = ", "), "\n")

cds <- readRDS(cds_path)
pg_present <- intersect(PG, rownames(exprs(cds)))
if (length(pg_present) == 0) {
  stop("None of the Block15 prognostic genes are present in the Monocle CDS.")
}
if (length(setdiff(PG, pg_present)) > 0) {
  warning("Missing genes in Monocle CDS: ", paste(setdiff(PG, pg_present), collapse = ", "))
}

if (!("Size_Factor" %in% colnames(pData(cds)))) {
  cds <- estimateSizeFactors(cds)
}

existing_ordering <- character(0)
if ("use_for_ordering" %in% colnames(fData(cds))) {
  existing_ordering <- rownames(fData(cds))[as.logical(fData(cds)$use_for_ordering)]
}
if (length(existing_ordering) < 50) {
  cds <- estimateDispersions(cds)
  disp <- dispersionTable(cds)
  disp <- disp[is.finite(disp$dispersion_empirical) & disp$mean_expression >= 0.1, ]
  disp <- disp[order(disp$dispersion_empirical, decreasing = TRUE), ]
  existing_ordering <- head(as.character(disp$gene_id), 500)
}
ordering_genes <- unique(c(pg_present, existing_ordering))
ordering_genes <- ordering_genes[ordering_genes %in% rownames(exprs(cds))]
cds <- setOrderingFilter(cds, ordering_genes)

cat("Cells:", ncol(exprs(cds)), "\n")
cat("Genes:", nrow(exprs(cds)), "\n")
cat("Ordering genes:", length(ordering_genes), "\n")
cat("State counts:\n")
print(table(pData(cds)$MechanicalState))

cat("Running Monocle DDRTree/orderCells...\n")
cds <- reduceDimension(cds, max_components = 2, method = "DDRTree", norm_method = "log")
cds <- orderCells(cds)

saveRDS(cds, file.path(monocle_dir, "block28_monocle2_block15_genes_cds.rds"))

pdata <- as.data.frame(pData(cds), stringsAsFactors = FALSE)
pdata$cell_id <- rownames(pdata)
expr_log <- t(log1p(as.matrix(exprs(cds)[pg_present, , drop = FALSE])))
expr_log <- as.data.frame(expr_log)
colnames(expr_log) <- paste0(pg_present, "_log1p")
expr_log$cell_id <- rownames(expr_log)
monocle_out <- left_join(pdata, expr_log, by = "cell_id")

keep_cols <- c(
  "cell_id", "sample", "site", "disease_group", "patient", "celltype",
  "MechanicalState", "Pseudotime", "State", paste0(pg_present, "_log1p")
)
keep_cols <- keep_cols[keep_cols %in% colnames(monocle_out)]
write.table(
  monocle_out[, keep_cols, drop = FALSE],
  file.path(data_dir, "block28_monocle_pseudotime.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

stat_rows <- list()
for (gene in pg_present) {
  y <- monocle_out[[paste0(gene, "_log1p")]]
  rho <- suppressWarnings(cor(monocle_out$Pseudotime, y, method = "spearman", use = "complete.obs"))
  ct <- suppressWarnings(cor.test(monocle_out$Pseudotime, y, method = "spearman", exact = FALSE))
  kw <- kruskal.test(y ~ monocle_out$MechanicalState)
  stat_rows[[gene]] <- data.frame(
    gene = gene,
    spearman_rho_pseudotime = rho,
    spearman_p_value = ct$p.value,
    kruskal_state_statistic = unname(kw$statistic),
    kruskal_state_p_value = kw$p.value,
    n_cells = sum(is.finite(y) & is.finite(monocle_out$Pseudotime)),
    stringsAsFactors = FALSE
  )
}
stats_df <- bind_rows(stat_rows)
write.table(
  stats_df,
  file.path(data_dir, "block28_monocle_pseudotime_gene_stats.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

traj_coords <- as.data.frame(t(reducedDimS(cds)))
colnames(traj_coords)[seq_len(min(2, ncol(traj_coords)))] <- c("Monocle_1", "Monocle_2")[seq_len(min(2, ncol(traj_coords)))]
traj_coords$cell_id <- rownames(traj_coords)
traj_df <- left_join(
  traj_coords,
  monocle_out[, c("cell_id", "MechanicalState", "Pseudotime", "site"), drop = FALSE],
  by = "cell_id"
)

p_state <- ggplot(traj_df, aes(Monocle_1, Monocle_2, color = MechanicalState)) +
  geom_point(size = 0.55, alpha = 0.75) +
  scale_color_manual(values = state_colors, drop = FALSE) +
  coord_equal() +
  labs(title = "Monocle DDRTree by HMS/MMS/LMS", x = "Component 1", y = "Component 2") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5), legend.position = "bottom")

p_time <- ggplot(traj_df, aes(Monocle_1, Monocle_2, color = Pseudotime)) +
  geom_point(size = 0.55, alpha = 0.8) +
  scale_color_viridis_c(option = "C") +
  coord_equal() +
  labs(title = "Monocle DDRTree pseudotime", x = "Component 1", y = "Component 2") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5), legend.position = "bottom")

ggsave(file.path(monocle_dir, "Fig28_Monocle_trajectory_by_state.png"), p_state, width = 7, height = 5.5, dpi = 300)
ggsave(file.path(monocle_dir, "Fig28_Monocle_trajectory_by_state.pdf"), p_state, width = 7, height = 5.5)
ggsave(file.path(monocle_dir, "Fig28_Monocle_trajectory_by_pseudotime.png"), p_time, width = 7, height = 5.5, dpi = 300)
ggsave(file.path(monocle_dir, "Fig28_Monocle_trajectory_by_pseudotime.pdf"), p_time, width = 7, height = 5.5)

plot_df <- monocle_out %>%
  select(cell_id, MechanicalState, Pseudotime, all_of(paste0(pg_present, "_log1p"))) %>%
  tidyr::pivot_longer(
    cols = all_of(paste0(pg_present, "_log1p")),
    names_to = "gene",
    values_to = "log1p_expression"
  )
plot_df$gene <- sub("_log1p$", "", plot_df$gene)
plot_df$gene <- factor(plot_df$gene, levels = pg_present)

p_custom <- ggplot(plot_df, aes(Pseudotime, log1p_expression, color = MechanicalState)) +
  geom_point(size = 0.25, alpha = 0.25) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 0.8) +
  facet_wrap(~ gene, ncol = 2, scales = "free_y") +
  scale_color_manual(values = state_colors, drop = FALSE) +
  labs(x = "Monocle pseudotime", y = "log1p(count)", color = "Mechanical state") +
  theme_bw(base_size = 11) +
  theme(
    strip.text = element_text(face = "bold"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

ggsave(file.path(fig_dir, "Block28_monocle_pseudotime_figure.png"), p_custom, width = 10, height = 7.5, dpi = 350)
ggsave(file.path(fig_dir, "Block28_monocle_pseudotime_figure.pdf"), p_custom, width = 10, height = 7.5)

p_master <- (p_state | p_time) / p_custom +
  plot_annotation(title = "Block28 Monocle analysis of Block15 prognostic genes") &
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(fig_dir, "Block28_monocle_master_figure.png"), p_master, width = 13, height = 12, dpi = 300)
ggsave(file.path(fig_dir, "Block28_monocle_master_figure.pdf"), p_master, width = 13, height = 12)

sink(file.path(out_dir, "summary_monocle.txt"))
cat("method\tR monocle package, Monocle 2 DDRTree/orderCells\n")
cat("source_cds\t", cds_path, "\n", sep = "")
cat("final_prognostic_genes\t", paste(PG, collapse = ","), "\n", sep = "")
cat("genes_present\t", paste(pg_present, collapse = ","), "\n", sep = "")
cat("cell_scope\tHMS/MMS/LMS key fibroblast cells from Block04/Block05\n")
cat("n_cells\t", ncol(exprs(cds)), "\n", sep = "")
cat("state_counts\t", paste(names(table(pData(cds)$MechanicalState)), as.integer(table(pData(cds)$MechanicalState)), sep = ":", collapse = ","), "\n", sep = "")
cat("ordering_genes\t", length(ordering_genes), "\n", sep = "")
cat("pseudotime_min\t", min(pData(cds)$Pseudotime, na.rm = TRUE), "\n", sep = "")
cat("pseudotime_max\t", max(pData(cds)$Pseudotime, na.rm = TRUE), "\n", sep = "")
cat("figure\t", file.path(fig_dir, "Block28_monocle_master_figure.png"), "\n", sep = "")
sink()

cat("Done. Monocle outputs written to ", monocle_dir, "\n", sep = "")
