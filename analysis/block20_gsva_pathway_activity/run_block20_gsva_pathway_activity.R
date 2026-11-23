options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(GSVA)
  library(msigdb)
  library(GSEABase)
  library(limma)
  library(ggplot2)
  library(magick)
})
# --- Locate the project root ---
find_project_root <- function(start_dir) {
  current <- normalizePath(start_dir, mustWork = TRUE)
  for (i in seq_len(8)) {
    if (dir.exists(file.path(current, "analysis")) && dir.exists(file.path(current, "data"))) {
      return(current)
    }
    parent <- dirname(current)
    if (identical(parent, current)) break
    current <- parent
  }
  stop("Could not locate project root from: ", start_dir)
}
script_file <- grep("^--file=", commandArgs(FALSE), value = TRUE)
start_dir <- if (length(script_file) == 1) dirname(sub("^--file=", "", script_file)) else getwd()
project_root <- find_project_root(start_dir)
setwd(project_root)


set.seed(20260501)

out_dir <- file.path(project_root, "results", "block20_gsva_pathway_activity")
fig_dir <- file.path(out_dir, "figures")
data_dir <- file.path(out_dir, "data")
code_dir <- file.path(out_dir, "code")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(code_dir, recursive = TRUE, showWarnings = FALSE)
unlink(list.files(data_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE, force = TRUE)
unlink(list.files(fig_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE, force = TRUE)

expr_path <- file.path(project_root, "data", "tcga_lihc", "processed", "expr_tpm.tsv")
risk_path <- file.path(project_root, "results", "block15_101_machine_learning", "data", "block15_tcga_risk_scores.tsv")
external_dir <- file.path(project_root, "external")

safe_short <- function(x, width = 44) {
  x <- gsub("^https?://www\\.gsea-msigdb\\.org/gsea/msigdb/human/geneset/", "", x)
  x <- gsub("^GOBP_", "", x)
  x <- gsub("^GO_", "", x)
  x <- gsub("^KEGG_", "", x)
  x <- gsub("_", " ", x, fixed = TRUE)
  x <- gsub("\\s+", " ", x)
  x <- trimws(x)
  ifelse(nchar(x) > width, paste0(substr(x, 1, width - 3), "..."), x)
}

prepare_symbol_expr <- function(expr_df) {
  expr_df <- expr_df[expr_df$gene_name != "" & !duplicated(expr_df$gene_name), ]
  rownames(expr_df) <- expr_df$gene_name
  expr_mat <- as.matrix(expr_df[, setdiff(colnames(expr_df), c("gene_id", "gene_name", "gene_type")), drop = FALSE])
  storage.mode(expr_mat) <- "numeric"
  expr_mat
}

find_local_msigdb_rds <- function() {
  candidates <- c(
    file.path(external_dir, "msigdb", "msigdb.v2023.1.hs.SYM.rds"),
    file.path(external_dir, "msigdb.v2023.1.hs.SYM.rds")
  )
  candidates[file.exists(candidates)][1]
}

subset_msigdb_exact <- function(gsc, collection, subcollection) {
  keep <- vapply(gsc, function(gs) {
    ct <- GSEABase::collectionType(gs)
    identical(tolower(GSEABase::bcCategory(ct)), tolower(collection)) &&
      identical(GSEABase::bcSubCategory(ct), subcollection)
  }, logical(1))
  gsc[keep]
}

gsc_to_pathways <- function(gsc, source_name, expr_symbols, min_size = 10, max_size = 500) {
  ids <- GSEABase::geneIds(gsc)
  descriptions <- vapply(gsc, function(gs) {
    desc <- GSEABase::description(gs)
    if (length(desc) == 0 || is.na(desc) || desc == "") GSEABase::setName(gs) else desc
  }, character(1))
  ids <- lapply(ids, function(x) intersect(unique(x), expr_symbols))
  keep <- lengths(ids) >= min_size & lengths(ids) <= max_size
  ids <- ids[keep]
  descriptions <- descriptions[keep]
  pathway_df <- data.frame(
    source = source_name,
    ID = names(ids),
    Description = unname(descriptions),
    gene_count = lengths(ids),
    stringsAsFactors = FALSE
  )
  list(gene_sets = ids, pathway_df = pathway_df)
}

load_msigdb_pathways <- function(expr_symbols) {
  local_rds <- find_local_msigdb_rds()
  if (is.na(local_rds)) {
    stop("Block20 requires the local MSigDB RDS. Expected external/msigdb/msigdb.v2023.1.hs.SYM.rds")
  }
  gsc <- readRDS(local_rds)
  go_gsc <- subset_msigdb_exact(gsc, "c5", "GO:BP")
  kegg_gsc <- subset_msigdb_exact(msigdb::appendKEGG(gsc, version = "2023.1"), "c2", "CP:KEGG")
  if (length(go_gsc) < 1 || length(kegg_gsc) < 1) {
    stop("MSigDB GO BP or KEGG gene sets could not be loaded from: ", local_rds)
  }
  go <- gsc_to_pathways(go_gsc, paste0("MSigDB GO BP via local Bioconductor ExperimentHub RDS: ", basename(local_rds)), expr_symbols)
  kegg <- gsc_to_pathways(kegg_gsc, paste0("MSigDB KEGG via local Bioconductor ExperimentHub RDS: ", basename(local_rds)), expr_symbols)
  gene_sets <- c(go$gene_sets, kegg$gene_sets)
  pathway_df <- rbind(go$pathway_df, kegg$pathway_df)
  list(
    gene_sets = gene_sets,
    pathway_df = pathway_df,
    go_source = unique(go$pathway_df$source)[1],
    kegg_source = unique(kegg$pathway_df$source)[1],
    reference_file = local_rds
  )
}

make_barplot <- function(df, title_text, outfile) {
  pdf_outfile <- sub("\\.png$", ".pdf", outfile, ignore.case = TRUE)
  df$label <- factor(df$label, levels = df$label[order(df$t_value)])
  p <- ggplot(df, aes(x = t_value, y = label, fill = direction_by_t)) +
    geom_vline(xintercept = 0, colour = "#94a3b8", linewidth = 0.7) +
    geom_col(width = 0.76, colour = NA) +
    geom_text(
      aes(
        x = ifelse(t_value > 0, t_value - 0.25, t_value + 0.25),
        label = sprintf("%.2f", t_value)
      ),
      size = 3.1,
      colour = "white",
      fontface = "bold",
      hjust = ifelse(df$t_value > 0, 1, 0)
    ) +
    scale_fill_manual(values = c("High risk" = "#d9a441", "Low risk" = "#2fa7a0")) +
    labs(
      title = title_text,
      subtitle = "t value of GSVA score, high-risk versus low-risk",
      x = "Differential pathway activity (t value)",
      y = NULL
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 18, colour = "#111827"),
      plot.subtitle = element_text(size = 10.5, colour = "#64748b"),
      axis.text.y = element_text(size = 10.5, colour = "#0f172a"),
      axis.text.x = element_text(size = 10, colour = "#334155"),
      axis.title.x = element_text(size = 12.5, face = "bold"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = "top",
      legend.title = element_blank(),
      legend.text = element_text(size = 10.5),
      plot.margin = margin(18, 32, 18, 18)
    ) +
    coord_cartesian(clip = "off")
  ggsave(outfile, p, width = 9.4, height = 5.8, dpi = 320, bg = "white")
  ggsave(pdf_outfile, p, width = 9.4, height = 5.8, bg = "white")
}

make_heatmap <- function(score_mat, pathway_df, risk_df, outfile) {
  pdf_outfile <- sub("\\.png$", ".pdf", outfile, ignore.case = TRUE)
  ord <- order(risk_df$risk_score, decreasing = FALSE)
  score_mat <- score_mat[pathway_df$ID, , drop = FALSE]
  rownames(score_mat) <- pathway_df$label
  score_mat <- score_mat[, ord, drop = FALSE]
  risk_df <- risk_df[ord, , drop = FALSE]

  z_mat <- t(scale(t(score_mat)))
  z_mat[!is.finite(z_mat)] <- 0

  long_df <- data.frame(
    pathway = rep(rownames(z_mat), times = ncol(z_mat)),
    sample_idx = rep(seq_len(ncol(z_mat)), each = nrow(z_mat)),
    z_score = as.numeric(z_mat),
    stringsAsFactors = FALSE
  )
  risk_bar <- data.frame(
    pathway = "Risk group",
    sample_idx = seq_len(nrow(risk_df)),
    z_score = ifelse(risk_df$risk_group == "High", 1, -1),
    stringsAsFactors = FALSE
  )
  plot_df <- rbind(long_df, risk_bar)

  pathway_levels <- c(rev(pathway_df$label), "Risk group")
  plot_df$pathway <- factor(plot_df$pathway, levels = pathway_levels)

  p <- ggplot(plot_df, aes(x = sample_idx, y = pathway, fill = z_score)) +
    geom_tile() +
    scale_fill_gradient2(
      low = "#2fa7a0",
      mid = "#f8fafc",
      high = "#d9a441",
      midpoint = 0,
      name = "Scaled GSVA"
    ) +
    labs(
      title = "Sample-level GSVA landscape across TCGA-LIHC risk groups",
      subtitle = "Samples ordered from low to high risk score; top bar shows risk-group assignment",
      x = "TCGA-LIHC tumors ordered by risk score",
      y = NULL
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 16, colour = "#111827"),
      plot.subtitle = element_text(size = 10.2, colour = "#64748b"),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y = element_text(size = 9.2, colour = "#0f172a"),
      panel.grid = element_blank(),
      legend.position = "right",
      legend.title = element_text(size = 10.5, face = "bold"),
      legend.text = element_text(size = 9.5),
      plot.margin = margin(18, 22, 18, 18)
    )
  ggsave(outfile, p, width = 14.2, height = 7.8, dpi = 320, bg = "white")
  ggsave(pdf_outfile, p, width = 14.2, height = 7.8, bg = "white")
}

assemble_master <- function(go_file, kegg_file, heatmap_file, outfile) {
  go_img <- image_scale(image_read(go_file), "1700x1050")
  kegg_img <- image_scale(image_read(kegg_file), "1700x1050")
  top_row <- image_append(c(go_img, kegg_img))
  heat_img <- image_scale(image_read(heatmap_file), "3400x1900")
  final_img <- image_append(c(top_row, heat_img), stack = TRUE)
  image_write(final_img, path = outfile, format = "png")
  image_write(final_img, path = sub("\\.png$", ".pdf", outfile), format = "pdf")
}

expr_df <- read.delim(expr_path, check.names = FALSE)
risk_df <- read.delim(risk_path, check.names = FALSE)

expr_mat_all <- prepare_symbol_expr(expr_df)
sample_ids <- intersect(risk_df$sample_id, colnames(expr_mat_all))
risk_df <- risk_df[match(sample_ids, risk_df$sample_id), ]
expr_mat <- log2(expr_mat_all[, sample_ids, drop = FALSE] + 1)
storage.mode(expr_mat) <- "numeric"

ref_sets <- load_msigdb_pathways(rownames(expr_mat))
gene_sets <- ref_sets$gene_sets
pathway_terms <- ref_sets$pathway_df
pathway_terms$label <- safe_short(ifelse(grepl("^https?://", pathway_terms$Description), pathway_terms$ID, pathway_terms$ID), width = 52)

gene_set_long <- do.call(
  rbind,
  lapply(names(gene_sets), function(id) {
    data.frame(ID = id, gene_symbol = gene_sets[[id]], stringsAsFactors = FALSE)
  })
)
write.table(gene_set_long, file.path(data_dir, "block20_pathway_gene_sets.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(pathway_terms, file.path(data_dir, "block20_msigdb_pathways_tested.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

gsva_param <- gsvaParam(exprData = expr_mat, geneSets = gene_sets, kcdf = "Gaussian", minSize = 10, maxSize = 500, verbose = FALSE)
gsva_scores <- gsva(gsva_param, verbose = FALSE)
gsva_scores <- as.matrix(gsva_scores)
storage.mode(gsva_scores) <- "numeric"
write.table(cbind(pathway_id = rownames(gsva_scores), as.data.frame(gsva_scores, check.names = FALSE)),
            file.path(data_dir, "block20_gsva_scores.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

design <- model.matrix(~ 0 + factor(risk_df$risk_group, levels = c("Low", "High")))
colnames(design) <- c("Low", "High")
fit <- lmFit(gsva_scores, design)
fit2 <- eBayes(contrasts.fit(fit, makeContrasts(High - Low, levels = design)))
gsva_diff <- topTable(fit2, number = Inf, sort.by = "t")
gsva_diff$ID <- rownames(gsva_diff)
gsva_diff <- merge(gsva_diff, pathway_terms, by = "ID", sort = FALSE)
gsva_diff$direction_by_t <- ifelse(gsva_diff$t > 0, "High risk", "Low risk")
gsva_diff$t_value <- as.numeric(gsva_diff$t)
gsva_diff$label <- safe_short(gsva_diff$ID, width = 46)
gsva_diff <- gsva_diff[order(gsva_diff$source, gsva_diff$t_value), ]
write.table(gsva_diff, file.path(data_dir, "block20_gsva_differential.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

go_df <- gsva_diff[gsva_diff$source == ref_sets$go_source, , drop = FALSE]
kegg_df <- gsva_diff[gsva_diff$source == ref_sets$kegg_source, , drop = FALSE]

select_top_for_plot <- function(df, n_each = 5) {
  high <- df[is.finite(df$t_value) & df$t_value > 0, , drop = FALSE]
  low <- df[is.finite(df$t_value) & df$t_value < 0, , drop = FALSE]
  high <- head(high[order(high$adj.P.Val, -high$t_value), , drop = FALSE], n_each)
  low <- head(low[order(low$adj.P.Val, low$t_value), , drop = FALSE], n_each)
  out <- rbind(low, high)
  out[order(out$t_value), , drop = FALSE]
}

go_plot_df <- select_top_for_plot(go_df, n_each = 5)
kegg_plot_df <- select_top_for_plot(kegg_df, n_each = 5)
selected_plot_df <- rbind(go_plot_df, kegg_plot_df)
write.table(selected_plot_df, file.path(data_dir, "block20_selected_pathways.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

go_panel <- file.path(fig_dir, "Block20_panel_A_GO_gsva_barplot.png")
kegg_panel <- file.path(fig_dir, "Block20_panel_B_KEGG_gsva_barplot.png")
heatmap_panel <- file.path(fig_dir, "Block20_panel_C_GSVA_heatmap.png")

make_barplot(go_plot_df, "MSigDB GO biological-process GSVA", go_panel)
make_barplot(kegg_plot_df, "MSigDB KEGG pathway GSVA", kegg_panel)
make_heatmap(gsva_scores[selected_plot_df$ID, , drop = FALSE], selected_plot_df[, c("ID", "label")], risk_df, heatmap_panel)

legacy_panel_map <- c(
  Block20A_go_gsva_barplot = "Block20_panel_A_GO_gsva_barplot",
  Block20B_kegg_gsva_barplot = "Block20_panel_B_KEGG_gsva_barplot",
  Block20C_gsva_heatmap = "Block20_panel_C_GSVA_heatmap"
)
for (legacy_name in names(legacy_panel_map)) {
  standard_name <- legacy_panel_map[[legacy_name]]
  file.copy(file.path(fig_dir, paste0(standard_name, ".png")), file.path(fig_dir, paste0(legacy_name, ".png")), overwrite = TRUE)
  file.copy(file.path(fig_dir, paste0(standard_name, ".pdf")), file.path(fig_dir, paste0(legacy_name, ".pdf")), overwrite = TRUE)
}

assemble_master(
  go_file = go_panel,
  kegg_file = kegg_panel,
  heatmap_file = heatmap_panel,
  outfile = file.path(fig_dir, "Block20_gsva_master_figure.png")
)

summary_lines <- c(
  paste0("n_tcga_tumor_samples = ", ncol(expr_mat)),
  paste0("risk_group_counts = ", paste(names(table(risk_df$risk_group)), table(risk_df$risk_group), sep = ":", collapse = ",")),
  paste0("msigdb_reference_file = ", basename(ref_sets$reference_file)),
  paste0("go_reference_source = ", ref_sets$go_source),
  paste0("kegg_reference_source = ", ref_sets$kegg_source),
  paste0("n_go_pathways_tested = ", nrow(go_df)),
  paste0("n_kegg_pathways_tested = ", nrow(kegg_df)),
  paste0("n_total_pathways_tested = ", nrow(gsva_diff)),
  paste0("master_figure = figures/Block20_gsva_master_figure.png"),
  paste0("individual_panels = ", paste(c("Block20_panel_A_GO_gsva_barplot.png", "Block20_panel_B_KEGG_gsva_barplot.png", "Block20_panel_C_GSVA_heatmap.png"), collapse = "; ")),
  paste0("go_high_top = ", paste(head(go_df$label[order(go_df$t_value, decreasing = TRUE)], 3), collapse = " | ")),
  paste0("go_low_top = ", paste(head(go_df$label[order(go_df$t_value, decreasing = FALSE)], 3), collapse = " | ")),
  paste0("kegg_high_top = ", paste(head(kegg_df$label[order(kegg_df$t_value, decreasing = TRUE)], 3), collapse = " | ")),
  paste0("kegg_low_top = ", paste(head(kegg_df$label[order(kegg_df$t_value, decreasing = FALSE)], 3), collapse = " | "))
)
writeLines(summary_lines, con = file.path(out_dir, "summary.txt"))

readme_lines <- c(
  "# Block 20: GSVA pathway activity",
  "",
  "Method implemented:",
  "- GSVA scores were calculated in TCGA-LIHC tumors using MSigDB GO BP and KEGG gene sets.",
  "- Differential pathway activity was compared between Block 15 high-risk and low-risk groups with limma.",
  "- The heatmap shows selected GO/KEGG pathways across samples ordered by Block 15 risk score.",
  "",
  paste0("Risk group counts: ", paste(names(table(risk_df$risk_group)), table(risk_df$risk_group), sep = ":", collapse = ", ")),
  paste0("GO pathways tested: ", nrow(go_df)),
  paste0("KEGG pathways tested: ", nrow(kegg_df)),
  "",
  "Main outputs:",
  "- `figures/Block20_gsva_master_figure.png`",
  "- `figures/Block20_panel_A_GO_gsva_barplot.png`",
  "- `figures/Block20_panel_B_KEGG_gsva_barplot.png`",
  "- `figures/Block20_panel_C_GSVA_heatmap.png`",
  "- `data/block20_gsva_differential.tsv`",
  "- `data/block20_selected_pathways.tsv`"
)
writeLines(readme_lines, con = file.path(out_dir, "README.md"))

file.copy(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), mustWork = TRUE),
          file.path(code_dir, "run_block20_gsva_pathway_activity.R"),
          overwrite = TRUE)
