options(stringsAsFactors = FALSE)
options(timeout = max(300, getOption("timeout")))

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(circlize)
  library(ggplotify)
  library(ggnewscale)
})

find_project_root <- function() {
  starts <- c(Sys.getenv("LIHC_PROJECT_ROOT", ""), getwd())
  script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(script_arg) > 0) {
    starts <- c(sub("^--file=", "", script_arg[[1]]), starts)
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

candidate_path <- file.path(project_root, "results", "block13_candidate_gene_identification", "data", "block13_candidate_genes.tsv")
universe_path <- file.path(project_root, "results", "block13_candidate_gene_identification", "data", "block13_tcga_bulk_deg_tumor_vs_normal.tsv")

out_dir <- file.path(project_root, "results", "block14_candidate_go_kegg_enrichment")
fig_dir <- file.path(out_dir, "figures")
data_dir <- file.path(out_dir, "data")
code_dir <- file.path(out_dir, "code")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(code_dir, recursive = TRUE, showWarnings = FALSE)

obsolete_files <- c(
  file.path(data_dir, c(
    "block14_GO_BP.tsv",
    "block14_GO_CC.tsv",
    "block14_GO_MF.tsv",
    "block14_GO_term_gene_coverage_membership.tsv",
    "block14_GO_top12_table.tsv",
    "block14_KEGG.tsv",
    "block14_KEGG_term_gene_coverage_membership.tsv"
  )),
  file.path(fig_dir, c(
    "Block14_GO_BP.png",
    "Block14_GO_BP.pdf",
    "Block14_GO_term_gene_coverage_standalone.png",
    "Block14_GO_term_gene_coverage_standalone.pdf",
    "Block14_KEGG_term_gene_coverage_standalone.png",
    "Block14_KEGG_term_gene_coverage_standalone.pdf",
    "Block14_candidate_gene_GO_KEGG_circular_table.png",
    "Block14_candidate_gene_GO_KEGG_circular_table.pdf"
  )),
  file.path(code_dir, c(
    "run_block14_coverage_go_kegg_enrichment.R",
    "run_block14_enrichment.R"
  )),
  file.path(out_dir, "summary.txt")
)
unlink(obsolete_files[file.exists(obsolete_files)], force = TRUE)

wrap_text <- function(x, width = 34) {
  vapply(x, function(s) paste(strwrap(s, width = width), collapse = "\n"), FUN.VALUE = character(1))
}

parse_ratio <- function(x) {
  parts <- strsplit(x, "/", fixed = TRUE)
  vapply(parts, function(z) as.numeric(z[1]) / as.numeric(z[2]), numeric(1))
}

split_gene_ids <- function(df, term_col = "Description") {
  if (nrow(df) == 0) return(data.frame())
  out <- do.call(rbind, lapply(seq_len(nrow(df)), function(i) {
    genes <- strsplit(df$geneID[i], "/", fixed = TRUE)[[1]]
    data.frame(
      term = rep(df[[term_col]][i], length(genes)),
      gene_symbol = genes,
      stringsAsFactors = FALSE
    )
  }))
  out
}

scale_to_range <- function(x, to = c(0.28, 1.0)) {
  if (length(x) == 0 || all(is.na(x))) return(x)
  rng <- range(x, na.rm = TRUE)
  if (diff(rng) == 0) return(rep(mean(to), length(x)))
  (x - rng[1]) / diff(rng) * diff(to) + to[1]
}

summarize_hit_genes <- function(x, max_lines = 4) {
  genes <- strsplit(x, "/", fixed = TRUE)[[1]]
  genes <- genes[genes != ""]
  if (length(genes) <= max_lines) {
    return(paste(genes, collapse = "\n"))
  }
  paste(c(head(genes, max_lines - 1), paste0("+", length(genes) - max_lines + 1, " genes")), collapse = "\n")
}

prepare_circular_df <- function(df, group_col, top_n = 15) {
  if (nrow(df) == 0) return(data.frame())
  out <- df %>%
    arrange(p.adjust, desc(Count)) %>%
    slice_head(n = top_n) %>%
    mutate(
      PlotID = ID,
      Group = .data[[group_col]],
      row_id = row_number(),
      x = row_number(),
      label_angle = 90 - 360 * (x - 0.5) / n(),
      label_hjust = ifelse(label_angle < -90, 1, 0),
      label_angle = ifelse(label_angle < -90, label_angle + 180, label_angle),
      Count_scaled = scale_to_range(Count, c(0.25, 0.95)),
      Rich_scaled = scale_to_range(RichFactor, c(0.25, 0.95)),
      FDR_scaled = scale_to_range(neglog10FDR, c(0.25, 0.95)),
      Description_wrapped = wrap_text(Description, width = 30),
      GeneLabel = vapply(geneID, summarize_hit_genes, FUN.VALUE = character(1))
    )
  out
}

make_circular_plot <- function(df, group_colors, title) {
  if (nrow(df) == 0) return(empty_plot(title, "No enriched terms to plot"))
  df <- df %>%
    arrange(Group, p.adjust, desc(Count)) %>%
    mutate(
      Group = factor(Group, levels = names(group_colors)),
      PlotID = as.character(PlotID),
      x = row_number(),
      xmin = x - 0.48,
      xmax = x + 0.48,
      Count_height = 1.02 + 2.02 * Count_scaled,
      FDR_y = 3.30,
      Rich_y = 3.62,
      tangent_angle_raw = -360 * (x - 0.5) / n(),
      label_angle = ifelse(tangent_angle_raw < -90, tangent_angle_raw + 180, tangent_angle_raw),
      label_hjust = 0.5
    )

  ring_df <- tidyr::expand_grid(
    x = seq_len(nrow(df)),
    y = c(1.50, 2.00, 2.50, 3.00, 3.30, 3.62)
  )

  ggplot(df) +
    geom_hline(data = data.frame(y = c(1.50, 2.00, 2.50, 3.00, 3.30, 3.62)), aes(yintercept = y),
      color = "#DADADA", linewidth = 0.25) +
    geom_segment(data = ring_df, aes(x = x, xend = x, y = 0.85, yend = 4.86),
      color = "#EFEFEF", linewidth = 0.22) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = 0.98, ymax = 3.12),
      fill = "#F0F0F0", color = "white", linewidth = 0.32) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = 1.02, ymax = Count_height, fill = Group),
      color = "white", linewidth = 0.35, alpha = 0.95) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = 4.03, ymax = 4.46, fill = Group),
      color = "white", linewidth = 0.45) +
    geom_text(aes(x = x, y = 4.26, label = PlotID, angle = label_angle),
      size = 2.0, fontface = "bold", color = "#2A2A2A", lineheight = 0.8) +
    geom_text(aes(x = x, y = 4.78, label = GeneLabel, angle = label_angle, hjust = label_hjust),
      size = 1.62, color = "#303030", lineheight = 0.82) +
    annotate("text", x = 0.5, y = 0.42,
      label = "Number of genes\n-log10(FDR)\nRich factor",
      size = 1.95, lineheight = 0.88, color = "#555555") +
    scale_fill_manual(values = group_colors, guide = guide_legend(title = "Class"), aesthetics = "fill") +
    geom_point(aes(x = x, y = FDR_y, color = neglog10FDR),
      shape = 15, size = 2.45, alpha = 0.96) +
    scale_color_gradient(low = "#FEE5D9", high = "#CB181D", name = "-log10(FDR)") +
    geom_point(aes(x = x, y = Rich_y, size = RichFactor),
      shape = 17, color = "#7D4A91", alpha = 0.94) +
    scale_size_continuous(name = "Rich factor", range = c(1.6, 3.4)) +
    coord_polar(theta = "x", clip = "off") +
    ylim(0, 5.18) +
    theme_void(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 8),
      legend.text = element_text(size = 7),
      plot.margin = margin(8, 24, 8, 8)
    ) +
    labs(title = title)
}

make_enrichment_table <- function(df, group_colors, title) {
  if (nrow(df) == 0) return(empty_plot(title, "No enriched terms to tabulate"))
  tab <- df %>%
    mutate(
      y = rev(seq_len(n())),
      Description_table = wrap_text(Description, width = 44),
      Group = factor(Group, levels = names(group_colors))
    )
  header <- data.frame(
    x = c(1, 2),
    y = max(tab$y) + 1,
    label = c("ID", "Description")
  )

  ggplot(tab) +
    geom_tile(aes(x = 1.5, y = y, fill = Group), width = 2, height = 0.92, color = "white", linewidth = 0.35) +
    geom_tile(data = header, aes(x = x, y = y), fill = "#EA7A24", width = 1, height = 0.92, color = "white", linewidth = 0.35) +
    geom_text(data = header, aes(x = x, y = y, label = label), color = "#5F3517", fontface = "bold", size = 3.2) +
    geom_text(aes(x = 1, y = y, label = ID), size = 2.8, color = "#3A3A3A") +
    geom_text(aes(x = 2, y = y, label = Description_table), size = 2.8, color = "#3A3A3A", lineheight = 0.9) +
    scale_fill_manual(values = group_colors, drop = FALSE) +
    scale_x_continuous(limits = c(0.5, 2.5), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.5, max(tab$y) + 1.5), expand = c(0, 0)) +
    theme_void(base_size = 10) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold", hjust = 0.5, size = 11),
      plot.margin = margin(8, 8, 8, 8)
    ) +
    labs(title = title)
}

empty_enrichment_df <- function() {
  data.frame(
    ID = character(),
    Description = character(),
    GeneRatio = character(),
    BgRatio = character(),
    pvalue = numeric(),
    p.adjust = numeric(),
    qvalue = numeric(),
    geneID = character(),
    Count = integer(),
    GeneRatio_num = numeric(),
    neglog10FDR = numeric(),
    stringsAsFactors = FALSE
  )
}

parse_enrichment_result <- function(x) {
  df <- as.data.frame(x)
  if (nrow(df) == 0) return(empty_enrichment_df())
  df$GeneRatio_num <- parse_ratio(df$GeneRatio)
  df$neglog10FDR <- -log10(pmax(df$p.adjust, 1e-300))
  df
}

empty_plot <- function(title, message) {
  ggplot() +
    annotate("text", x = 0, y = 0, label = message, size = 4.2, color = "#555555") +
    xlim(-1, 1) +
    ylim(-1, 1) +
    theme_void(base_size = 11) +
    labs(title = title)
}

candidate_df <- read.delim(candidate_path, check.names = FALSE)
universe_df <- read.delim(universe_path, check.names = FALSE)

logfc_col <- if ("tcga_logFC" %in% names(candidate_df)) {
  "tcga_logFC"
} else if ("logFC" %in% names(candidate_df)) {
  "logFC"
} else {
  stop("Candidate table must contain tcga_logFC or logFC for plotting.")
}
candidate_df$bulk_logFC <- candidate_df[[logfc_col]]
candidate_symbols <- unique(candidate_df$gene_symbol)
universe_symbols <- unique(universe_df$gene_symbol)

candidate_map <- bitr(candidate_symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
universe_map <- bitr(universe_symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

ego <- enrichGO(
  gene = unique(candidate_map$ENTREZID),
  universe = unique(universe_map$ENTREZID),
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "ALL",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)

ekegg_raw <- enrichKEGG(
  gene = unique(candidate_map$ENTREZID),
  universe = unique(universe_map$ENTREZID),
  organism = "hsa",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2
)
ekegg <- setReadable(ekegg_raw, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

go_df <- parse_enrichment_result(ego)
kegg_df <- parse_enrichment_result(ekegg)

go_top <- go_df %>%
  arrange(ONTOLOGY, p.adjust, desc(Count)) %>%
  group_by(ONTOLOGY) %>%
  slice_head(n = 5) %>%
  ungroup()

kegg_top <- kegg_df %>%
  arrange(p.adjust, desc(Count)) %>%
  slice_head(n = 15)

go_top$Description_wrapped <- wrap_text(go_top$Description, width = 30)
kegg_top$Description_wrapped <- wrap_text(kegg_top$Description, width = 30)

candidate_plot_order <- candidate_df %>%
  arrange(desc(bulk_logFC), gene_symbol) %>%
  pull(gene_symbol)

go_membership <- split_gene_ids(go_top, "Description_wrapped") %>%
  left_join(candidate_df %>% select(gene_symbol, bulk_logFC), by = "gene_symbol")
kegg_membership <- split_gene_ids(kegg_top, "Description_wrapped") %>%
  left_join(candidate_df %>% select(gene_symbol, bulk_logFC), by = "gene_symbol")

if (nrow(go_membership) > 0) {
  go_membership$gene_symbol <- factor(go_membership$gene_symbol, levels = candidate_plot_order)
  go_membership$term <- factor(go_membership$term, levels = rev(go_top$Description_wrapped))
}
if (nrow(kegg_membership) > 0) {
  kegg_membership$gene_symbol <- factor(kegg_membership$gene_symbol, levels = candidate_plot_order)
  kegg_membership$term <- factor(kegg_membership$term, levels = rev(kegg_top$Description_wrapped))
}

go_top$Description_wrapped <- factor(go_top$Description_wrapped, levels = rev(unique(go_top$Description_wrapped)))
kegg_top$Description_wrapped <- factor(kegg_top$Description_wrapped, levels = rev(unique(kegg_top$Description_wrapped)))

write.table(go_df, file.path(data_dir, "block14_go_enrichment_all.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(kegg_df, file.path(data_dir, "block14_kegg_enrichment_all.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(go_top, file.path(data_dir, "block14_go_enrichment_top_terms.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(kegg_top, file.path(data_dir, "block14_kegg_enrichment_top_terms.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(go_membership, file.path(data_dir, "block14_go_top_term_gene_membership.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(kegg_membership, file.path(data_dir, "block14_kegg_top_term_gene_membership.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

p1 <- if (nrow(go_top) > 0) {
  ggplot(go_top, aes(GeneRatio_num, Description_wrapped, size = Count, color = neglog10FDR)) +
    geom_point(alpha = 0.92) +
    facet_grid(ONTOLOGY ~ ., scales = "free_y", space = "free_y") +
    scale_color_gradient(low = "#FDB863", high = "#B2182B") +
    theme_bw(base_size = 11) +
    theme(
      strip.background = element_rect(fill = "#F5F5F5"),
      strip.text = element_text(face = "bold"),
      panel.grid.minor = element_blank()
    ) +
    labs(title = "GO enrichment", x = "Gene ratio", y = NULL, color = "-log10(FDR)", size = "Count")
} else {
  empty_plot("GO enrichment", "No GO terms passed FDR < 0.05")
}

p2 <- if (nrow(go_membership) > 0) {
  ggplot(go_membership, aes(gene_symbol, term, color = bulk_logFC, size = abs(bulk_logFC))) +
    geom_point(alpha = 0.95) +
    scale_color_gradient2(low = "#3B4CC0", mid = "white", high = "#B40426", midpoint = 1.5) +
    scale_size(range = c(2.5, 6.5)) +
    theme_bw(base_size = 10.5) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      panel.grid.major = element_line(color = "#F0F0F0"),
      panel.grid.minor = element_blank()
    ) +
    labs(title = "GO term-gene coverage", x = NULL, y = NULL, color = "TCGA\nlog2FC", size = "|log2FC|")
} else {
  empty_plot("GO term-gene coverage", "No enriched GO term-gene links to plot")
}

p3 <- if (nrow(kegg_top) > 0) {
  ggplot(kegg_top, aes(GeneRatio_num, Description_wrapped, size = Count, color = neglog10FDR)) +
    geom_point(alpha = 0.92) +
    scale_color_gradient(low = "#FDB863", high = "#B2182B") +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank()) +
    labs(title = "KEGG enrichment", x = "Gene ratio", y = NULL, color = "-log10(FDR)", size = "Count")
} else {
  empty_plot("KEGG enrichment", "No KEGG pathways passed FDR < 0.05")
}

p4 <- if (nrow(kegg_membership) > 0) {
  ggplot(kegg_membership, aes(gene_symbol, term, color = bulk_logFC, size = abs(bulk_logFC))) +
    geom_point(alpha = 0.95) +
    scale_color_gradient2(low = "#3B4CC0", mid = "white", high = "#B40426", midpoint = 1.5) +
    scale_size(range = c(2.5, 6.5)) +
    theme_bw(base_size = 10.5) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      panel.grid.major = element_line(color = "#F0F0F0"),
      panel.grid.minor = element_blank()
    ) +
    labs(title = "KEGG term-gene coverage", x = NULL, y = NULL, color = "TCGA\nlog2FC", size = "|log2FC|")
} else {
  empty_plot("KEGG term-gene coverage", "No enriched KEGG term-gene links to plot")
}

panel <- ((p1 | p2) / (p3 | p4)) +
  plot_annotation(
    title = "Block 14. GO and KEGG enrichment of candidate genes",
    subtitle = "clusterProfiler enrichment using Block 13 candidate genes with the TCGA-LIHC tested transcriptome as background",
    tag_levels = "A"
  ) &
  theme(
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 11),
    plot.tag = element_text(face = "bold", size = 14),
    plot.margin = margin(8, 8, 8, 8)
  )

ggsave(file.path(fig_dir, "Block14_candidate_gene_GO_KEGG_enrichment.png"), panel, width = 18, height = 13.5, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block14_candidate_gene_GO_KEGG_enrichment.pdf"), panel, width = 18, height = 13.5, bg = "white")
ggsave(file.path(fig_dir, "Block14_panel_A_GO_enrichment_dotplot.png"), p1, width = 8.8, height = 6.3, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block14_panel_A_GO_enrichment_dotplot.pdf"), p1, width = 8.8, height = 6.3, bg = "white")
ggsave(file.path(fig_dir, "Block14_panel_B_GO_term_gene_coverage.png"), p2, width = 8.8, height = 6.3, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block14_panel_B_GO_term_gene_coverage.pdf"), p2, width = 8.8, height = 6.3, bg = "white")
ggsave(file.path(fig_dir, "Block14_panel_C_KEGG_enrichment_dotplot.png"), p3, width = 8.8, height = 5.8, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block14_panel_C_KEGG_enrichment_dotplot.pdf"), p3, width = 8.8, height = 5.8, bg = "white")
ggsave(file.path(fig_dir, "Block14_panel_D_KEGG_term_gene_coverage.png"), p4, width = 8.8, height = 5.8, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block14_panel_D_KEGG_term_gene_coverage.pdf"), p4, width = 8.8, height = 5.8, bg = "white")

go_circle_df <- go_top %>%
  arrange(ONTOLOGY, p.adjust, desc(Count)) %>%
  mutate(Group = ONTOLOGY) %>%
  prepare_circular_df("Group", top_n = nrow(.))
kegg_circle_df <- kegg_top %>%
  arrange(p.adjust, desc(Count)) %>%
  mutate(Group = "KEGG") %>%
  prepare_circular_df("Group", top_n = nrow(.))

go_ref_colors <- c("BP" = "#F2C300", "CC" = "#92CF63", "MF" = "#16B6C7")
kegg_ref_colors <- c("KEGG" = "#F2C300")

p_go_circle <- make_circular_plot(go_circle_df, go_ref_colors, "GO enrichment")
p_go_table <- make_enrichment_table(go_circle_df, go_ref_colors, "GO terms")
p_kegg_circle <- make_circular_plot(kegg_circle_df, kegg_ref_colors, "KEGG enrichment")
p_kegg_table <- make_enrichment_table(kegg_circle_df, kegg_ref_colors, "KEGG pathways")

reference_style_panel <- ((p_go_circle | p_go_table) / (p_kegg_circle | p_kegg_table)) +
  plot_layout(widths = c(1.08, 1), heights = c(1, 1)) +
  plot_annotation(
    title = "Block 14. Candidate-gene GO and KEGG enrichment",
    subtitle = sprintf("Reference-style circular plots and term tables generated from the current %d Block 13 candidate genes", length(candidate_symbols)),
    tag_levels = "A"
  ) &
  theme(
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 11),
    plot.tag = element_text(face = "bold", size = 14)
  )

ggsave(file.path(fig_dir, "Block14_candidate_gene_GO_KEGG_circular_table.png"), reference_style_panel, width = 15.5, height = 13.2, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block14_candidate_gene_GO_KEGG_circular_table.pdf"), reference_style_panel, width = 15.5, height = 13.2, bg = "white")
ggsave(file.path(fig_dir, "Block14_panel_E_GO_circular_enrichment.png"), p_go_circle, width = 7.8, height = 6.5, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block14_panel_E_GO_circular_enrichment.pdf"), p_go_circle, width = 7.8, height = 6.5, bg = "white")
ggsave(file.path(fig_dir, "Block14_panel_F_GO_term_table.png"), p_go_table, width = 7.5, height = 6.5, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block14_panel_F_GO_term_table.pdf"), p_go_table, width = 7.5, height = 6.5, bg = "white")
ggsave(file.path(fig_dir, "Block14_panel_G_KEGG_circular_enrichment.png"), p_kegg_circle, width = 7.8, height = 6.5, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block14_panel_G_KEGG_circular_enrichment.pdf"), p_kegg_circle, width = 7.8, height = 6.5, bg = "white")
ggsave(file.path(fig_dir, "Block14_panel_H_KEGG_term_table.png"), p_kegg_table, width = 7.5, height = 6.5, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block14_panel_H_KEGG_term_table.pdf"), p_kegg_table, width = 7.5, height = 6.5, bg = "white")

summary_lines <- c(
  "# Block 14: GO and KEGG enrichment of candidate genes",
  "",
  sprintf("- Candidate genes tested: %d", length(candidate_symbols)),
  sprintf("- Candidate genes mapped to Entrez IDs: %d", nrow(candidate_map)),
  sprintf("- GO enriched terms (FDR < 0.05): %d", nrow(go_df)),
  sprintf("- KEGG enriched terms (FDR < 0.05): %d", nrow(kegg_df)),
  sprintf("- Candidate log2FC column used for plotting: %s", logfc_col),
  "- Master figures: figures/Block14_candidate_gene_GO_KEGG_enrichment.png; figures/Block14_candidate_gene_GO_KEGG_circular_table.png",
  "- Individual panels: Block14_panel_A_GO_enrichment_dotplot.png; Block14_panel_B_GO_term_gene_coverage.png; Block14_panel_C_KEGG_enrichment_dotplot.png; Block14_panel_D_KEGG_term_gene_coverage.png; Block14_panel_E_GO_circular_enrichment.png; Block14_panel_F_GO_term_table.png; Block14_panel_G_KEGG_circular_enrichment.png; Block14_panel_H_KEGG_term_table.png",
  "- Reference-style circular/table figure uses true Block 14 enrichment results, not the example terms in the analysis plan figure.",
  "- In the circular plots, GO/KEGG IDs are placed inside the outer class-colored ring; outside labels show the candidate genes hit by each term with a four-line cap.",
  "",
  "## Top GO terms",
  if (nrow(go_top) > 0) paste0("- ", go_top$ONTOLOGY, ": ", as.character(go_top$Description), " (FDR=", signif(go_top$p.adjust, 3), ")") else "- None at FDR < 0.05",
  "",
  "## Top KEGG terms",
  if (nrow(kegg_top) > 0) paste0("- ", as.character(kegg_top$Description), " (FDR=", signif(kegg_top$p.adjust, 3), ")") else "- None at FDR < 0.05"
)
writeLines(summary_lines, con = file.path(out_dir, "README.md"))
writeLines(summary_lines, con = file.path(out_dir, "summary.txt"))
