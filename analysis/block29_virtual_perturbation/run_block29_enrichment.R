#!/usr/bin/env Rscript
# Block29: GO & KEGG Enrichment for Top10 scTenifoldKnk Perturbed Genes
# =====================================================================
# For each prognostic gene KD, perform GO (BP/CC/MF) and KEGG enrichment
# on the top 10 most perturbed genes identified by scTenifoldKnk.

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(ggplot2)
  library(dplyr)
  library(DOSE)
  library(KEGGREST)
})

options(timeout = 300)

script_file <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(script_file) == 1) {
  here <- normalizePath(dirname(sub("^--file=", "", script_file)))
} else {
  here <- getwd()
}
proj_dir <- here
repeat {
  if (dir.exists(file.path(proj_dir, "analysis")) && dir.exists(file.path(proj_dir, "data"))) break
  parent <- dirname(proj_dir)
  if (identical(parent, proj_dir)) stop("Could not locate project root.")
  proj_dir <- parent
}
setwd(proj_dir)

out_dir <- "results/block29_virtual_perturbation"
data_dir <- file.path(out_dir, "data")
fig_dir <- file.path(out_dir, "figures")
enrich_dir <- file.path(out_dir, "enrichment")
dir.create(enrich_dir, showWarnings = FALSE, recursive = TRUE)

PG <- read.delim(
  "results/block15_101_machine_learning/data/block15_final_model_features.tsv",
  stringsAsFactors = FALSE
)$gene_symbol

cat("=", rep("=", 58), "\n", sep="")
cat("Block29: GO & KEGG Enrichment — Top10 Perturbed Genes\n")
cat("=", rep("=", 58), "\n", sep="")

kegg_fallback_cache <- NULL

load_kegg_fallback <- function() {
  if (!is.null(kegg_fallback_cache)) return(kegg_fallback_cache)
  cat("    Loading KEGG TERM2GENE fallback with KEGGREST...\n")
  links <- KEGGREST::keggLink("pathway", "hsa")
  pathways <- KEGGREST::keggList("pathway", "hsa")
  term2gene <- data.frame(
    term = sub("^path:", "", unname(links)),
    gene = sub("^hsa:", "", names(links)),
    stringsAsFactors = FALSE
  )
  term2name <- data.frame(
    term = sub("^path:", "", names(pathways)),
    name = sub(" - Homo sapiens \\(human\\)$", "", unname(pathways)),
    stringsAsFactors = FALSE
  )
  kegg_fallback_cache <<- list(term2gene = term2gene, term2name = term2name)
  kegg_fallback_cache
}

run_kegg_enrichment <- function(genes_entrez) {
  primary <- tryCatch({
    enrichKEGG(
      gene = genes_entrez,
      organism = "hsa",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.2
    )
  }, error = function(e) {
    cat(sprintf("      enrichKEGG primary failed: %s\n", e$message))
    NULL
  })
  if (!is.null(primary) && nrow(primary) > 0) {
    return(primary)
  }
  fallback <- tryCatch({
    kegg <- load_kegg_fallback()
    enricher(
      gene = as.character(genes_entrez),
      TERM2GENE = kegg$term2gene,
      TERM2NAME = kegg$term2name,
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.2
    )
  }, error = function(e) {
    cat(sprintf("      KEGG fallback skipped: %s\n", e$message))
    NULL
  })
  fallback
}

# ---- 1. Load top10 genes for each prognostic gene ----
cat("\n[1] Loading top10 perturbed genes...\n")
top10_lists <- list()
for (pg in PG) {
  fname <- file.path(data_dir, paste0("block29_top10_", pg, "_for_enrichment.txt"))
  if (file.exists(fname)) {
    genes <- readLines(fname)
    genes <- genes[genes != "" & !is.na(genes)]
    top10_lists[[pg]] <- genes
    cat(sprintf("    %s: %d genes — %s\n", pg, length(genes),
                paste(head(genes, 5), collapse = ", ")))
  } else {
    cat(sprintf("    %s: file not found\n", pg))
  }
}

if (length(top10_lists) == 0) {
  cat("ERROR: No top10 gene files found. Run run_block29_perturbation.py first.\n")
  quit(status = 1)
}

# ---- 2. Convert gene symbols to ENTREZ IDs ----
cat("\n[2] Converting gene symbols to ENTREZ IDs...\n")

all_top_genes <- unique(unlist(top10_lists))
cat(sprintf("    %d unique genes across all PGs\n", length(all_top_genes)))

gene_id_map <- bitr(all_top_genes,
                    fromType = "SYMBOL",
                    toType = "ENTREZID",
                    OrgDb = org.Hs.eg.db)
cat(sprintf("    %d / %d genes mapped to ENTREZ\n", nrow(gene_id_map), length(all_top_genes)))

# Show unmapped genes
unmapped <- setdiff(all_top_genes, gene_id_map$SYMBOL)
if (length(unmapped) > 0) {
  cat(sprintf("    Unmapped: %s\n", paste(unmapped, collapse = ", ")))
}

# ---- 3. GO enrichment per prognostic gene ----
cat("\n[3] Running GO enrichment (BP, CC, MF)...\n")

all_go_results <- list()
all_kegg_results <- list()

for (pg in PG) {
  if (!pg %in% names(top10_lists)) next

  genes_sym <- top10_lists[[pg]]
  genes_entrez <- gene_id_map$ENTREZID[gene_id_map$SYMBOL %in% genes_sym]

  if (length(genes_entrez) < 3) {
    cat(sprintf("    %s: too few mapped genes (%d), skipping\n", pg, length(genes_entrez)))
    next
  }

  cat(sprintf("\n    --- %s (%d genes) ---\n", pg, length(genes_entrez)))

  # GO BP
  go_bp <- enrichGO(
    gene = genes_entrez,
    OrgDb = org.Hs.eg.db,
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2,
    readable = TRUE
  )

  # GO CC
  go_cc <- enrichGO(
    gene = genes_entrez,
    OrgDb = org.Hs.eg.db,
    ont = "CC",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2,
    readable = TRUE
  )

  # GO MF
  go_mf <- enrichGO(
    gene = genes_entrez,
    OrgDb = org.Hs.eg.db,
    ont = "MF",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2,
    readable = TRUE
  )

  # KEGG
  kegg_res <- run_kegg_enrichment(genes_entrez)

  all_go_results[[pg]] <- list(BP = go_bp, CC = go_cc, MF = go_mf)
  all_kegg_results[[pg]] <- kegg_res

  # Print summary
  for (ont in c("BP", "CC", "MF")) {
    res <- all_go_results[[pg]][[ont]]
    if (!is.null(res) && nrow(res) > 0) {
      cat(sprintf("      GO %s: %d terms enriched (top: %s)\n",
                  ont, nrow(res),
                  paste(head(res$Description, 2), collapse = "; ")))
    } else {
      cat(sprintf("      GO %s: 0 terms enriched\n", ont))
    }
  }

  if (!is.null(kegg_res) && nrow(kegg_res) > 0) {
    cat(sprintf("      KEGG: %d pathways (top: %s)\n",
                nrow(kegg_res),
                paste(head(kegg_res$Description, 2), collapse = "; ")))
  } else {
    cat("      KEGG: 0 pathways enriched\n")
  }
}

# ---- 4. Save enrichment tables ----
cat("\n[4] Saving enrichment results...\n")

for (pg in names(all_go_results)) {
  for (ont in c("BP", "CC", "MF")) {
    res <- all_go_results[[pg]][[ont]]
    if (!is.null(res) && nrow(res) > 0) {
      write.table(as.data.frame(res),
                  file.path(enrich_dir, paste0("block29_GO_", ont, "_", pg, ".tsv")),
                  sep = "\t", row.names = FALSE, quote = FALSE)
    }
  }
  kegg_res <- all_kegg_results[[pg]]
  if (!is.null(kegg_res) && nrow(kegg_res) > 0) {
    write.table(as.data.frame(kegg_res),
                file.path(enrich_dir, paste0("block29_KEGG_", pg, ".tsv")),
                sep = "\t", row.names = FALSE, quote = FALSE)
  }
}

# ---- 5. Combined GO/KEGG dotplot figure ----
cat("\n[5] Generating enrichment figure...\n")

# Collect top GO BP terms across all PGs
all_bp <- list()
for (pg in names(all_go_results)) {
  bp <- all_go_results[[pg]]$BP
  if (!is.null(bp) && nrow(bp) > 0) {
    bp_df <- as.data.frame(bp)
    bp_df$PG <- pg
    bp_df$GeneRatio_num <- sapply(strsplit(bp_df$GeneRatio, "/"),
                                   function(x) as.numeric(x[1]) / as.numeric(x[2]))
    all_bp[[pg]] <- bp_df
  }
}

if (length(all_bp) > 0) {
  combined_bp <- bind_rows(all_bp)
  # Take top 5 per PG
  top_terms <- combined_bp %>%
    group_by(PG) %>%
    top_n(5, wt = -p.adjust) %>%
    ungroup()

  p_go <- ggplot(top_terms, aes(x = PG, y = reorder(Description, -p.adjust))) +
    geom_point(aes(size = GeneRatio_num, color = p.adjust)) +
    scale_color_gradient(low = "red", high = "blue", name = "p.adjust") +
    scale_size_continuous(name = "GeneRatio") +
    theme_minimal(base_size = 11) +
    theme(
      axis.text.y = element_text(size = 8),
      axis.text.x = element_text(face = "bold", size = 10),
      panel.grid.major = element_line(linewidth = 0.3),
      panel.grid.minor = element_blank()
    ) +
    labs(x = "Perturbed Gene (scTenifoldKnk KO)",
         y = "GO Biological Process",
         title = "GO Enrichment: Top5 Perturbed Gene Sets per KO")

  ggsave(file.path(fig_dir, "Block29_GO_enrichment_dotplot.pdf"), p_go,
         width = 14, height = 8, dpi = 300)
  ggsave(file.path(fig_dir, "Block29_GO_enrichment_dotplot.png"), p_go,
         width = 14, height = 8, dpi = 300)

  cat("    GO dotplot saved\n")
}

# Combined KEGG dotplot
all_kegg <- list()
for (pg in names(all_kegg_results)) {
  kr <- all_kegg_results[[pg]]
  if (!is.null(kr) && nrow(kr) > 0) {
    kr_df <- as.data.frame(kr)
    kr_df$PG <- pg
    kr_df$GeneRatio_num <- sapply(strsplit(kr_df$GeneRatio, "/"),
                                   function(x) as.numeric(x[1]) / as.numeric(x[2]))
    all_kegg[[pg]] <- kr_df
  }
}

if (length(all_kegg) > 0) {
  combined_kegg <- bind_rows(all_kegg)
  top_kegg <- combined_kegg %>%
    group_by(PG) %>%
    top_n(5, wt = -p.adjust) %>%
    ungroup()

  p_kegg <- ggplot(top_kegg, aes(x = PG, y = reorder(Description, -p.adjust))) +
    geom_point(aes(size = GeneRatio_num, color = p.adjust)) +
    scale_color_gradient(low = "red", high = "blue", name = "p.adjust") +
    scale_size_continuous(name = "GeneRatio") +
    theme_minimal(base_size = 11) +
    theme(
      axis.text.y = element_text(size = 8),
      axis.text.x = element_text(face = "bold", size = 10),
      panel.grid.major = element_line(linewidth = 0.3),
      panel.grid.minor = element_blank()
    ) +
    labs(x = "Perturbed Gene (scTenifoldKnk KO)",
         y = "KEGG Pathway",
         title = "KEGG Enrichment: Top5 Perturbed Gene Sets per KO")

  ggsave(file.path(fig_dir, "Block29_KEGG_enrichment_dotplot.pdf"), p_kegg,
         width = 12, height = 8, dpi = 300)
  ggsave(file.path(fig_dir, "Block29_KEGG_enrichment_dotplot.png"), p_kegg,
         width = 12, height = 8, dpi = 300)

  cat("    KEGG dotplot saved\n")
}

# ---- 6. Summary ----
cat("\n[6] Writing enrichment summary...\n")
sink(file.path(out_dir, "summary_enrichment.txt"))
cat("method\tclusterProfiler + org.Hs.eg.db\n")
cat("gene_sets\ttop10 perturbed genes per scTenifoldKnk KO\n")
cat("kegg_method\tenrichKEGG with KEGGREST TERM2GENE fallback\n")
for (pg in names(all_go_results)) {
  for (ont in c("BP", "CC", "MF")) {
    res <- all_go_results[[pg]][[ont]]
    n_terms <- if (is.null(res)) 0 else nrow(res)
    cat(sprintf("GO_%s_%s\t%d\n", ont, pg, n_terms))
  }
  kr <- all_kegg_results[[pg]]
  n_kegg <- if (is.null(kr)) 0 else nrow(kr)
  cat(sprintf("KEGG_%s\t%d\n", pg, n_kegg))
}
sink()

cat("\nDone. Enrichment output in:", enrich_dir, "\n")
