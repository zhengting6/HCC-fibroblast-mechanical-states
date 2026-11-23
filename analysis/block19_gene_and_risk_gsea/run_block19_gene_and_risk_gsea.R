options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(msigdbr)
  library(msigdb)
  library(GSEABase)
  library(enrichplot)
  library(ggplot2)
  library(limma)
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

out_dir <- file.path(project_root, "results", "block19_gene_and_risk_gsea")
fig_dir <- file.path(out_dir, "figures")
data_dir <- file.path(out_dir, "data")
code_dir <- file.path(out_dir, "code")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(code_dir, recursive = TRUE, showWarnings = FALSE)

unlink(list.files(data_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE, force = TRUE)
unlink(list.files(fig_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE, force = TRUE)

feature_path <- file.path(project_root, "results", "block15_101_machine_learning", "data", "block15_final_model_features.tsv")
risk_path <- file.path(project_root, "results", "block15_101_machine_learning", "data", "block15_tcga_risk_scores.tsv")
expr_path <- file.path(project_root, "data", "tcga_lihc", "processed", "expr_tpm.tsv")
external_dir <- file.path(project_root, "external")

safe_short <- function(x, width = 48) {
  x <- gsub("_", " ", x, fixed = TRUE)
  x <- gsub("HALLMARK ", "", x, fixed = TRUE)
  x <- gsub("^GO_", "", x)
  x <- gsub("^KEGG_", "", x)
  x <- gsub("\\s+", " ", x)
  x <- trimws(x)
  ifelse(nchar(x) > width, paste0(substr(x, 1, width - 3), "..."), x)
}

plot_term_label <- function(id, description = id, width = 34) {
  label <- ifelse(grepl("^https?://", description) | nchar(description) > 60, id, description)
  label <- ifelse(is.na(label) | label == "", id, label)
  label <- gsub("^https?://www\\.gsea-msigdb\\.org/gsea/msigdb/human/geneset/", "", label)
  label <- gsub("^GOBP_", "", label)
  label <- gsub("^GOMF_", "", label)
  label <- gsub("^GOCC_", "", label)
  label <- gsub("^GO_", "", label)
  label <- gsub("^KEGG_", "", label)
  label <- gsub("_", " ", label, fixed = TRUE)
  label <- gsub("\\s+", " ", label)
  label <- trimws(label)
  ifelse(nchar(label) > width, paste0(substr(label, 1, width - 3), "..."), label)
}

result_status_plot <- function(title_text, subtitle_text, body_text = "No pathways met the enrichment-selection criteria.") {
  ggplot() +
    annotate("text", x = 0.5, y = 0.62, label = title_text, fontface = "bold", size = 6.5, colour = "#1f2937") +
    annotate("text", x = 0.5, y = 0.48, label = subtitle_text, size = 4.4, colour = "#475569") +
    annotate("text", x = 0.5, y = 0.32, label = body_text, size = 4.6, colour = "#64748b") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void() +
    theme(plot.margin = margin(18, 18, 18, 18))
}

prepare_symbol_expression <- function(expr_df) {
  expr_df <- expr_df[expr_df$gene_name != "" & !duplicated(expr_df$gene_name), ]
  rownames(expr_df) <- expr_df$gene_name
  expr_mat <- as.matrix(expr_df[, setdiff(colnames(expr_df), c("gene_id", "gene_name", "gene_type")), drop = FALSE])
  storage.mode(expr_mat) <- "numeric"
  expr_mat
}

prepare_gene_list <- function(stat_vec) {
  stat_df <- data.frame(
    SYMBOL = names(stat_vec),
    stat = as.numeric(stat_vec),
    stringsAsFactors = FALSE
  )
  stat_df <- stat_df[is.finite(stat_df$stat) & !is.na(stat_df$SYMBOL) & stat_df$SYMBOL != "", ]
  stat_df <- stat_df[!duplicated(stat_df$SYMBOL), ]
  stat_df <- stat_df[order(abs(stat_df$stat), decreasing = TRUE), ]
  stat_df <- stat_df[!duplicated(stat_df$SYMBOL), ]
  if (nrow(stat_df) < 100) return(numeric())
  gene_list <- stat_df$stat
  names(gene_list) <- stat_df$SYMBOL
  sort(gene_list, decreasing = TRUE)
}

find_local_gmt <- function(pattern) {
  roots <- unique(c(project_root, external_dir, tools::R_user_dir("msigdbr", "cache")))
  roots <- roots[dir.exists(roots)]
  files <- unlist(lapply(roots, function(root) {
    list.files(root, pattern = "\\.gmt$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  }), use.names = FALSE)
  hits <- files[grepl(pattern, basename(files), ignore.case = TRUE)]
  if (length(hits) > 0) hits[1] else NA_character_
}

find_local_msigdb_rds <- function() {
  candidates <- c(
    file.path(external_dir, "msigdb", "msigdb.v2023.1.hs.SYM.rds"),
    file.path(external_dir, "msigdb.v2023.1.hs.SYM.rds")
  )
  candidates[file.exists(candidates)][1]
}

gmt_to_reference <- function(gmt_path, source_name) {
  gsc <- GSEABase::getGmt(gmt_path)
  ids <- GSEABase::geneIds(gsc)
  t2g <- stack(ids)
  colnames(t2g) <- c("gene_symbol", "gs_name")
  t2g <- unique(t2g[, c("gs_name", "gene_symbol")])
  t2n <- data.frame(
    gs_name = names(ids),
    term_name = names(ids),
    stringsAsFactors = FALSE
  )
  list(t2g = t2g, t2n = t2n, source = source_name)
}

gsc_to_reference <- function(gsc, source_name) {
  ids <- GSEABase::geneIds(gsc)
  term_names <- vapply(gsc, function(gs) {
    desc <- GSEABase::description(gs)
    if (length(desc) == 0 || is.na(desc) || desc == "") GSEABase::setName(gs) else desc
  }, character(1))
  t2g <- stack(ids)
  colnames(t2g) <- c("gene_symbol", "gs_name")
  t2g <- unique(t2g[, c("gs_name", "gene_symbol")])
  t2n <- data.frame(
    gs_name = names(ids),
    term_name = unname(term_names),
    stringsAsFactors = FALSE
  )
  list(t2g = t2g, t2n = t2n, source = source_name)
}

subset_msigdb_exact <- function(gsc, collection, subcollection) {
  keep <- vapply(gsc, function(gs) {
    ct <- GSEABase::collectionType(gs)
    identical(tolower(GSEABase::bcCategory(ct)), tolower(collection)) &&
      identical(GSEABase::bcSubCategory(ct), subcollection)
  }, logical(1))
  gsc[keep]
}

require_nonempty_msigdb <- function(ref, expr_symbols, label) {
  ref$t2g <- ref$t2g[ref$t2g$gene_symbol %in% expr_symbols, , drop = FALSE]
  if (nrow(ref$t2g) < 1) {
    stop(label, " MSigDB reference has no overlap with the expression matrix gene symbols.")
  }
  ref
}

load_msigdb_reference <- function(collection, subcollection, expr_symbols, local_pattern, label) {
  local_gmt <- find_local_gmt(local_pattern)
  if (!is.na(local_gmt)) {
    ref <- gmt_to_reference(local_gmt, paste0("MSigDB ", label, " GMT: ", basename(local_gmt)))
    return(require_nonempty_msigdb(ref, expr_symbols, label))
  }

  local_rds <- find_local_msigdb_rds()
  if (!is.na(local_rds)) {
    msig_gsc_local <- readRDS(local_rds)
    if (identical(collection, "C2") && identical(subcollection, "CP:KEGG")) {
      msig_gsc_local <- msigdb::appendKEGG(msig_gsc_local, version = "2023.1")
    }
    sub_gsc <- subset_msigdb_exact(msig_gsc_local, tolower(collection), subcollection)
    if (inherits(sub_gsc, "GeneSetCollection") && length(sub_gsc) > 0) {
      ref <- gsc_to_reference(sub_gsc, paste0("MSigDB ", label, " via local Bioconductor ExperimentHub RDS: ", basename(local_rds)))
      return(require_nonempty_msigdb(ref, expr_symbols, label))
    }
  }

  msig_tbl <- tryCatch(
    msigdbr(species = "Homo sapiens", collection = collection, subcollection = subcollection),
    error = function(e) e
  )
  if (is.data.frame(msig_tbl) && nrow(msig_tbl) > 0) {
    ref <- list(
      t2g = unique(msig_tbl[, c("gs_name", "gene_symbol")]),
      t2n = unique(data.frame(gs_name = msig_tbl$gs_name, term_name = msig_tbl$gs_name, stringsAsFactors = FALSE)),
      source = paste0("MSigDB ", label, " via msigdbr")
    )
    return(require_nonempty_msigdb(ref, expr_symbols, label))
  }

  msig_gsc <- tryCatch({
    gsc <- msigdb::getMsigdb(org = "hs", id = "SYM", version = "2023.1")
    msigdb::appendKEGG(gsc, version = "2023.1")
  }, error = function(e) e)
  if (inherits(msig_gsc, "GeneSetCollection")) {
    sub_gsc <- tryCatch(
      subset_msigdb_exact(msig_gsc, tolower(collection), subcollection),
      error = function(e) e
    )
    if (inherits(sub_gsc, "GeneSetCollection") && length(sub_gsc) > 0) {
      ref <- gsc_to_reference(sub_gsc, paste0("MSigDB ", label, " via Bioconductor msigdb 2023.1"))
      return(require_nonempty_msigdb(ref, expr_symbols, label))
    }
  }

  stop(
    "Block19 requires MSigDB ", label, " gene sets, but none could be loaded. ",
    "Searched local GMT files under project/external/msigdbr cache, then tried msigdbr and Bioconductor msigdb. ",
    "msigdbr error: ",
    if (inherits(msig_tbl, "error")) conditionMessage(msig_tbl) else "none",
    "; msigdb error: ",
    if (inherits(msig_gsc, "error")) conditionMessage(msig_gsc) else "none"
  )
}

build_reference_sets <- function(expr_symbols) {
  go_ref <- load_msigdb_reference(
    collection = "C5",
    subcollection = "GO:BP",
    expr_symbols = expr_symbols,
    local_pattern = "c5.*go.*bp|go.*bp.*symbols|msigdb.*go.*bp",
    label = "GO BP"
  )
  kegg_ref <- load_msigdb_reference(
    collection = "C2",
    subcollection = "CP:KEGG",
    expr_symbols = expr_symbols,
    local_pattern = "c2.*cp.*kegg|kegg.*symbols|msigdb.*kegg",
    label = "KEGG"
  )

  list(
    go_t2g = go_ref$t2g,
    go_t2n = go_ref$t2n,
    go_source = go_ref$source,
    kegg_t2g = kegg_ref$t2g,
    kegg_t2n = kegg_ref$t2n,
    kegg_source = kegg_ref$source,
    note = paste(go_ref$source, kegg_ref$source, sep = " | ")
  )
}

run_gsea_pair <- function(gene_list, ref_sets) {
  go_res <- tryCatch(
    GSEA(
      geneList = gene_list,
      minGSSize = 10,
      maxGSSize = 500,
      pvalueCutoff = 1,
      pAdjustMethod = "BH",
      eps = 0,
      TERM2GENE = ref_sets$go_t2g,
      TERM2NAME = ref_sets$go_t2n,
      verbose = FALSE
    ),
    error = function(e) NULL
  )

  kegg_res <- tryCatch(
    GSEA(
      geneList = gene_list,
      minGSSize = 10,
      maxGSSize = 500,
      pvalueCutoff = 1,
      pAdjustMethod = "BH",
      eps = 0,
      TERM2GENE = ref_sets$kegg_t2g,
      TERM2NAME = ref_sets$kegg_t2n,
      verbose = FALSE
    ),
    error = function(e) NULL
  )

  list(go = go_res, kegg = kegg_res)
}

gsea_to_df <- function(gsea_obj, source_name) {
  if (is.null(gsea_obj)) {
    return(data.frame())
  }
  out <- as.data.frame(gsea_obj)
  if (nrow(out) < 1) {
    return(data.frame())
  }
  out$row_id <- seq_len(nrow(out))
  out$source <- source_name
  out
}

pick_single_gene_terms <- function(go_df, kegg_df) {
  pos_go <- go_df[is.finite(go_df$NES) & go_df$NES > 0, , drop = FALSE]
  pos_kegg <- kegg_df[is.finite(kegg_df$NES) & kegg_df$NES > 0, , drop = FALSE]

  if (nrow(pos_go) < 1 && nrow(pos_kegg) < 1) {
    pos_go <- go_df[is.finite(go_df$NES), , drop = FALSE]
    pos_kegg <- kegg_df[is.finite(kegg_df$NES), , drop = FALSE]
  }

  best_go <- if (nrow(pos_go) > 0) pos_go[order(pos_go$p.adjust, -abs(pos_go$NES)), ][1, , drop = FALSE] else data.frame()
  best_kegg <- if (nrow(pos_kegg) > 0) pos_kegg[order(pos_kegg$p.adjust, -abs(pos_kegg$NES)), ][1, , drop = FALSE] else data.frame()

  if (nrow(best_go) < 1 && nrow(best_kegg) < 1) {
    return(list(source = NA_character_, row_ids = integer(0), labels = character(0)))
  }

  if (nrow(best_go) > 0 && (nrow(best_kegg) < 1 || best_go$p.adjust <= best_kegg$p.adjust)) {
    use_df <- pos_go[order(pos_go$p.adjust, -abs(pos_go$NES)), , drop = FALSE]
    source_name <- unique(go_df$source)[1]
  } else {
    use_df <- pos_kegg[order(pos_kegg$p.adjust, -abs(pos_kegg$NES)), , drop = FALSE]
    source_name <- unique(kegg_df$source)[1]
  }

  use_df <- head(use_df, 2)
  list(
    source = source_name,
    row_ids = use_df$row_id,
    labels = safe_short(use_df$Description, width = 40)
  )
}

pick_direction_terms <- function(gsea_df, direction = c("positive", "negative"), n = 5) {
  direction <- match.arg(direction)
  if (nrow(gsea_df) < 1) {
    return(integer(0))
  }
  if (direction == "positive") {
    sub_df <- gsea_df[is.finite(gsea_df$NES) & gsea_df$NES > 0, , drop = FALSE]
    sub_df <- sub_df[order(sub_df$p.adjust, -sub_df$NES), , drop = FALSE]
  } else {
    sub_df <- gsea_df[is.finite(gsea_df$NES) & gsea_df$NES < 0, , drop = FALSE]
    sub_df <- sub_df[order(sub_df$p.adjust, sub_df$NES), , drop = FALSE]
  }
  if (nrow(sub_df) < 1) {
    return(integer(0))
  }
  head(sub_df$row_id, n)
}

save_gsea_overlay <- function(gsea_obj, gene_set_ids, outfile, title_text, subtitle_text, colors) {
  pdf_outfile <- sub("\\.png$", ".pdf", outfile, ignore.case = TRUE)
  if (is.null(gsea_obj) || length(gene_set_ids) < 1) {
    p <- result_status_plot(title_text, subtitle_text)
    ggsave(outfile, p, width = 8, height = 6.2, dpi = 320, bg = "white")
    ggsave(pdf_outfile, p, width = 8, height = 6.2, bg = "white")
    return(invisible(NULL))
  }

  gene_set_ids <- gene_set_ids[gene_set_ids >= 1 & gene_set_ids <= nrow(as.data.frame(gsea_obj))]
  if (length(gene_set_ids) < 1) {
    p <- result_status_plot(title_text, subtitle_text)
    ggsave(outfile, p, width = 8, height = 6.2, dpi = 320, bg = "white")
    ggsave(pdf_outfile, p, width = 8, height = 6.2, bg = "white")
    return(invisible(NULL))
  }

  plot_obj <- gsea_obj
  plot_obj@result$Description <- plot_term_label(plot_obj@result$ID, plot_obj@result$Description)

  base_plot <- tryCatch(
    gseaplot2(
      plot_obj,
      geneSetID = gene_set_ids,
      title = title_text,
      base_size = 12,
      rel_heights = c(1.35, 0.45, 0.8),
      subplots = 1:3,
      pvalue_table = FALSE,
      ES_geom = "line",
      color = colors[seq_along(gene_set_ids)]
    ),
    error = function(e) NULL
  )

  if (is.null(base_plot)) {
    p <- result_status_plot(title_text, subtitle_text, body_text = "The enrichment curve could not be rendered for this comparison.")
    ggsave(outfile, p, width = 8, height = 6.2, dpi = 320, bg = "white")
    ggsave(pdf_outfile, p, width = 8, height = 6.2, bg = "white")
    return(invisible(NULL))
  }

  png(outfile, width = 2600, height = 2000, res = 260, bg = "white")
  print(base_plot)
  dev.off()
  pdf(pdf_outfile, width = 10, height = 7.7, bg = "white")
  print(base_plot)
  dev.off()
}

assemble_master <- function(top_files, bottom_files, outfile) {
  make_grid <- function(files, label_prefix) {
    imgs <- lapply(files, image_read)
    imgs <- lapply(imgs, function(img) image_scale(img, "1600x1240!"))
    if (length(imgs) == 0) {
      imgs <- list(image_blank(width = 1600, height = 1240, color = "white"))
    }
    while (length(imgs) %% 2 != 0) {
      imgs[[length(imgs) + 1]] <- image_blank(width = 1600, height = 1240, color = "white")
    }
    rows <- list()
    for (i in seq(1, length(imgs), by = 2)) {
      rows[[length(rows) + 1]] <- image_append(c(imgs[[i]], imgs[[i + 1]]))
    }
    image_append(do.call(c, rows), stack = TRUE)
  }

  top_block <- make_grid(top_files, "single_gene")
  bottom_block <- make_grid(bottom_files, "risk_group")
  final_img <- image_append(c(top_block, bottom_block), stack = TRUE)
  image_write(final_img, path = outfile, format = "png")
  image_write(final_img, path = sub("\\.png$", ".pdf", outfile), format = "pdf")
}

assemble_master_legacy <- function(top_files, bottom_files, outfile) {
  top_imgs <- lapply(top_files, image_read)
  top_imgs <- lapply(top_imgs, function(img) image_scale(img, "1600x1240"))
  top_row1 <- image_append(do.call(c, top_imgs[1:2]))
  top_row2 <- image_append(do.call(c, top_imgs[3:4]))
  top_block <- image_append(c(top_row1, top_row2), stack = TRUE)

  bottom_imgs <- lapply(bottom_files, image_read)
  bottom_imgs <- lapply(bottom_imgs, function(img) image_scale(img, "1600x1240"))
  bottom_row1 <- image_append(do.call(c, bottom_imgs[1:2]))
  bottom_row2 <- image_append(do.call(c, bottom_imgs[3:4]))
  bottom_block <- image_append(c(bottom_row1, bottom_row2), stack = TRUE)

  final_img <- image_append(c(top_block, bottom_block), stack = TRUE)
  image_write(final_img, path = outfile, format = "png")
}

features <- read.delim(feature_path, check.names = FALSE)
risk_scores <- read.delim(risk_path, check.names = FALSE)
expr_df <- read.delim(expr_path, check.names = FALSE)

feature_genes <- unique(features$gene_symbol)
expr_mat_all <- prepare_symbol_expression(expr_df)

sample_ids <- intersect(risk_scores$sample_id, colnames(expr_mat_all))
risk_scores <- risk_scores[match(sample_ids, risk_scores$sample_id), ]
expr_mat <- log2(expr_mat_all[, sample_ids, drop = FALSE] + 1)
storage.mode(expr_mat) <- "numeric"
ref_sets <- build_reference_sets(rownames(expr_mat))

single_gene_summary <- list()
single_gene_panel_files <- character()
single_gene_standard_panel_files <- character()

single_gene_palette <- c("#cc4c5a", "#5b8bd9", "#62a87c")

for (gene in feature_genes) {
  gene_out_base <- file.path(data_dir, paste0("block19_single_gene_", gene))
  if (!gene %in% rownames(expr_mat)) {
    next
  }

  target_expr <- as.numeric(expr_mat[gene, ])
  cor_vec <- apply(expr_mat, 1, function(x) suppressWarnings(cor(as.numeric(x), target_expr, method = "spearman")))
  cor_vec[gene] <- NA_real_
  cor_df <- data.frame(gene_symbol = names(cor_vec), spearman_rho = as.numeric(cor_vec), stringsAsFactors = FALSE)
  cor_df <- cor_df[order(cor_df$spearman_rho, decreasing = TRUE), ]
  write.table(cor_df, paste0(gene_out_base, "_correlation_ranking.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  gene_list <- prepare_gene_list(cor_vec)
  gsea_pair <- run_gsea_pair(gene_list, ref_sets)
  go_df <- gsea_to_df(gsea_pair$go, ref_sets$go_source)
  kegg_df <- gsea_to_df(gsea_pair$kegg, ref_sets$kegg_source)

  write.table(go_df, paste0(gene_out_base, "_gsea_go.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(kegg_df, paste0(gene_out_base, "_gsea_kegg.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  pick <- pick_single_gene_terms(go_df, kegg_df)
  panel_letter <- LETTERS[length(single_gene_panel_files) + 1]
  standard_panel_file <- file.path(fig_dir, paste0("Block19_panel_", panel_letter, "_", gene, "_single_gene_gsea.png"))
  panel_file <- file.path(fig_dir, paste0("Block19_", gene, "_single_gene_gsea.png"))

  if (identical(pick$source, ref_sets$go_source)) {
    subtitle_text <- if (length(pick$labels) > 0) paste(pick$labels, collapse = " | ") else "Top positively associated GO BP programs"
    save_gsea_overlay(
      gsea_pair$go,
      gene_set_ids = pick$row_ids,
      outfile = standard_panel_file,
      title_text = paste0(gene, ": single-gene GSEA"),
      subtitle_text = paste0("Top GO BP programs positively associated with ", gene, " expression"),
      colors = single_gene_palette
    )
  } else if (identical(pick$source, ref_sets$kegg_source)) {
    subtitle_text <- if (length(pick$labels) > 0) paste(pick$labels, collapse = " | ") else "Top positively associated KEGG programs"
    save_gsea_overlay(
      gsea_pair$kegg,
      gene_set_ids = pick$row_ids,
      outfile = standard_panel_file,
      title_text = paste0(gene, ": single-gene GSEA"),
      subtitle_text = paste0("Top KEGG programs positively associated with ", gene, " expression"),
      colors = single_gene_palette
    )
  } else {
    p <- result_status_plot(
      title_text = paste0(gene, ": single-gene GSEA"),
      subtitle_text = "No stable positive GO/KEGG enrichment available."
    )
    ggsave(standard_panel_file, p, width = 8, height = 6.2, dpi = 320, bg = "white")
    ggsave(sub("\\.png$", ".pdf", standard_panel_file), p, width = 8, height = 6.2, bg = "white")
  }
  file.copy(standard_panel_file, panel_file, overwrite = TRUE)
  file.copy(sub("\\.png$", ".pdf", standard_panel_file), sub("\\.png$", ".pdf", panel_file), overwrite = TRUE)

  panel_terms <- rbind(go_df, kegg_df)
  if (nrow(panel_terms) > 0) {
    panel_terms$gene_symbol <- gene
    panel_terms$selected_for_panel <- panel_terms$row_id %in% pick$row_ids & panel_terms$source == pick$source
    single_gene_summary[[gene]] <- panel_terms
  }
  single_gene_panel_files <- c(single_gene_panel_files, panel_file)
  single_gene_standard_panel_files <- c(single_gene_standard_panel_files, standard_panel_file)
}

single_gene_summary_df <- if (length(single_gene_summary) > 0) {
  do.call(rbind, single_gene_summary)
} else {
  data.frame()
}
write.table(single_gene_summary_df, file.path(data_dir, "block19_single_gene_gsea_all.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
single_gene_top_df <- if (nrow(single_gene_summary_df) > 0) {
  single_gene_summary_df[single_gene_summary_df$selected_for_panel, , drop = FALSE]
} else {
  data.frame()
}
if (nrow(single_gene_top_df) > 0) {
  single_gene_top_df$label_short <- safe_short(single_gene_top_df$Description, width = 55)
}
write.table(single_gene_top_df, file.path(data_dir, "block19_single_gene_gsea_top_terms.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

design <- model.matrix(~ 0 + factor(risk_scores$risk_group, levels = c("Low", "High")))
colnames(design) <- c("Low", "High")
fit <- lmFit(expr_mat, design)
contrast <- makeContrasts(High - Low, levels = design)
fit2 <- eBayes(contrasts.fit(fit, contrast))
risk_deg <- topTable(fit2, number = Inf, sort.by = "t")
risk_deg$gene_symbol <- rownames(risk_deg)
write.table(risk_deg, file.path(data_dir, "block19_risk_group_deg.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

risk_gene_list <- prepare_gene_list(setNames(risk_deg$t, risk_deg$gene_symbol))
risk_pair <- run_gsea_pair(risk_gene_list, ref_sets)
risk_go_df <- gsea_to_df(risk_pair$go, ref_sets$go_source)
risk_kegg_df <- gsea_to_df(risk_pair$kegg, ref_sets$kegg_source)
write.table(risk_go_df, file.path(data_dir, "block19_risk_group_gsea_go.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(risk_kegg_df, file.path(data_dir, "block19_risk_group_gsea_kegg.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

risk_palette <- c("#cf5a6a", "#5b8bd9", "#62a87c", "#e09f3e", "#8b6fb4")

go_low_ids <- pick_direction_terms(risk_go_df, direction = "negative", n = 5)
go_high_ids <- pick_direction_terms(risk_go_df, direction = "positive", n = 5)
kegg_low_ids <- pick_direction_terms(risk_kegg_df, direction = "negative", n = 5)
kegg_high_ids <- pick_direction_terms(risk_kegg_df, direction = "positive", n = 5)

save_gsea_overlay(
  risk_pair$go,
  gene_set_ids = go_low_ids,
  outfile = file.path(fig_dir, "Block19_panel_E_GO_low_risk_gsea.png"),
  title_text = "GO programs enriched in low-risk tumors",
  subtitle_text = "Negative NES terms from High vs Low differential ranking",
  colors = risk_palette
)
save_gsea_overlay(
  risk_pair$go,
  gene_set_ids = go_high_ids,
  outfile = file.path(fig_dir, "Block19_panel_F_GO_high_risk_gsea.png"),
  title_text = "GO programs enriched in high-risk tumors",
  subtitle_text = "Positive NES terms from High vs Low differential ranking",
  colors = risk_palette
)
save_gsea_overlay(
  risk_pair$kegg,
  gene_set_ids = kegg_low_ids,
  outfile = file.path(fig_dir, "Block19_panel_G_KEGG_low_risk_gsea.png"),
  title_text = "KEGG programs enriched in low-risk tumors",
  subtitle_text = "Negative NES terms from High vs Low differential ranking",
  colors = risk_palette
)
save_gsea_overlay(
  risk_pair$kegg,
  gene_set_ids = kegg_high_ids,
  outfile = file.path(fig_dir, "Block19_panel_H_KEGG_high_risk_gsea.png"),
  title_text = "KEGG programs enriched in high-risk tumors",
  subtitle_text = "Positive NES terms from High vs Low differential ranking",
  colors = risk_palette
)

risk_panel_map <- c(
  Block19_GO_low_risk_gsea = "Block19_panel_E_GO_low_risk_gsea",
  Block19_GO_high_risk_gsea = "Block19_panel_F_GO_high_risk_gsea",
  Block19_KEGG_low_risk_gsea = "Block19_panel_G_KEGG_low_risk_gsea",
  Block19_KEGG_high_risk_gsea = "Block19_panel_H_KEGG_high_risk_gsea"
)
for (legacy_name in names(risk_panel_map)) {
  standard_name <- risk_panel_map[[legacy_name]]
  file.copy(file.path(fig_dir, paste0(standard_name, ".png")), file.path(fig_dir, paste0(legacy_name, ".png")), overwrite = TRUE)
  file.copy(file.path(fig_dir, paste0(standard_name, ".pdf")), file.path(fig_dir, paste0(legacy_name, ".pdf")), overwrite = TRUE)
}

risk_top_terms <- rbind(
  transform(risk_go_df[risk_go_df$row_id %in% go_low_ids, , drop = FALSE], direction = "Low risk"),
  transform(risk_go_df[risk_go_df$row_id %in% go_high_ids, , drop = FALSE], direction = "High risk"),
  transform(risk_kegg_df[risk_kegg_df$row_id %in% kegg_low_ids, , drop = FALSE], direction = "Low risk"),
  transform(risk_kegg_df[risk_kegg_df$row_id %in% kegg_high_ids, , drop = FALSE], direction = "High risk")
)
if (nrow(risk_top_terms) > 0) {
  risk_top_terms$label_short <- safe_short(risk_top_terms$Description, width = 60)
}
write.table(risk_top_terms, file.path(data_dir, "block19_risk_group_gsea_top_terms.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

master_file <- file.path(fig_dir, "Block19_gene_and_risk_gsea_master_figure.png")
assemble_master(
  top_files = single_gene_standard_panel_files,
  bottom_files = c(
    file.path(fig_dir, "Block19_panel_E_GO_low_risk_gsea.png"),
    file.path(fig_dir, "Block19_panel_F_GO_high_risk_gsea.png"),
    file.path(fig_dir, "Block19_panel_G_KEGG_low_risk_gsea.png"),
    file.path(fig_dir, "Block19_panel_H_KEGG_high_risk_gsea.png")
  ),
  outfile = master_file
)

summary_lines <- c(
  paste0("n_feature_genes = ", length(feature_genes)),
  paste0("feature_genes = ", paste(feature_genes, collapse = ",")),
  paste0("n_tcga_tumor_samples = ", ncol(expr_mat)),
  paste0("go_reference_source = ", ref_sets$go_source),
  paste0("kegg_reference_source = ", ref_sets$kegg_source),
  paste0("reference_note = ", ifelse(nchar(ref_sets$note) > 0, ref_sets$note, "MSigDB reference loaded from local msigdbr cache")),
  paste0("risk_group_counts = ", paste(names(table(risk_scores$risk_group)), table(risk_scores$risk_group), sep = ":", collapse = ",")),
  paste0("master_figure = figures/", basename(master_file)),
  paste0("individual_panels = ", paste(c(basename(single_gene_standard_panel_files), paste0(risk_panel_map, ".png")), collapse = "; ")),
  paste0("single_gene_panels = ", paste(basename(single_gene_panel_files), collapse = ",")),
  paste0("single_gene_top_terms = ", if (nrow(single_gene_top_df) > 0) paste(paste0(single_gene_top_df$gene_symbol, ":", safe_short(single_gene_top_df$Description, 40)), collapse = " | ") else "none"),
  paste0("risk_go_low_terms = ", if (length(go_low_ids) > 0) paste(safe_short(risk_go_df$Description[match(go_low_ids, risk_go_df$row_id)], 40), collapse = " | ") else "none"),
  paste0("risk_go_high_terms = ", if (length(go_high_ids) > 0) paste(safe_short(risk_go_df$Description[match(go_high_ids, risk_go_df$row_id)], 40), collapse = " | ") else "none"),
  paste0("risk_kegg_low_terms = ", if (length(kegg_low_ids) > 0) paste(safe_short(risk_kegg_df$Description[match(kegg_low_ids, risk_kegg_df$row_id)], 40), collapse = " | ") else "none"),
  paste0("risk_kegg_high_terms = ", if (length(kegg_high_ids) > 0) paste(safe_short(risk_kegg_df$Description[match(kegg_high_ids, risk_kegg_df$row_id)], 40), collapse = " | ") else "none")
)
writeLines(summary_lines, con = file.path(out_dir, "summary.txt"))

readme_lines <- c(
  "# Block 19: single-gene and risk-group GSEA",
  "",
  "Method implemented:",
  "- Each Block 15 prognostic gene was analyzed by single-gene GSEA using Spearman correlation ranking across TCGA-LIHC tumors.",
  "- High-risk vs low-risk differential expression was calculated from the Block 15 TCGA risk groups.",
  "- GO BP and KEGG MSigDB gene sets were used as references.",
  "",
  paste0("Block 15 prognostic genes: ", paste(feature_genes, collapse = ", ")),
  paste0("Risk group counts: ", paste(names(table(risk_scores$risk_group)), table(risk_scores$risk_group), sep = ":", collapse = ", ")),
  "",
  "Main outputs:",
  "- `figures/Block19_gene_and_risk_gsea_master_figure.png`",
  "- `figures/Block19_panel_A_VEGFA_single_gene_gsea.png` through `figures/Block19_panel_D_PLOD1_single_gene_gsea.png`",
  "- `figures/Block19_panel_E_GO_low_risk_gsea.png`",
  "- `figures/Block19_panel_F_GO_high_risk_gsea.png`",
  "- `figures/Block19_panel_G_KEGG_low_risk_gsea.png`",
  "- `figures/Block19_panel_H_KEGG_high_risk_gsea.png`",
  "- `data/block19_single_gene_gsea_all.tsv`",
  "- `data/block19_risk_group_gsea_go.tsv`",
  "- `data/block19_risk_group_gsea_kegg.tsv`"
)
writeLines(readme_lines, con = file.path(out_dir, "README.md"))

file.copy(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), mustWork = TRUE),
          file.path(code_dir, "run_block19_gene_and_risk_gsea.R"),
          overwrite = TRUE)

message("Block 19 outputs written to: ", out_dir)
