#!/usr/bin/env Rscript
# Block29: Recompute scTenifoldKnk p-values using chi-square (df=1)
# ================================================================
# The analysis protocol ranks perturbed genes by projection-distance change
# and assign p values using a chi-square distribution with df = 1.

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

PG <- read.delim(
  "results/block15_101_machine_learning/data/block15_final_model_features.tsv",
  stringsAsFactors = FALSE
)$gene_symbol
data_dir <- file.path("results", "block29_virtual_perturbation", "data")

cat("Block29: Chi-square (df=1) p-value correction for scTenifoldKnk\n")
cat(paste0(rep("=", 60), collapse = ""), "\n")

summary_rows <- list()

for (pg in PG) {
  f <- file.path(data_dir, paste0("block29_sctenifoldknk_", pg, "_perturbed_genes.tsv"))
  if (!file.exists(f)) {
    cat(sprintf("%s: file not found, skip\n", pg))
    next
  }

  dr <- read.table(f, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  cat(sprintf("\n=== %s: %d genes ===\n", pg, nrow(dr)))

  numeric_cols <- intersect(c("distance", "Z", "FC", "p.value", "p.adj", "chi2_stat"), colnames(dr))
  for (col in numeric_cols) {
    dr[[col]] <- suppressWarnings(as.numeric(dr[[col]]))
  }

  # Chi-square test (df=1):
  # H0: no projection-distance perturbation after pseudo-knockout.
  # scTenifoldKnk reports a Z statistic for differential regulation; using
  # Z^2 gives the df=1 chi-square statistic. If an
  # older file lacks Z, fall back to an empirical distance scaling.
  if ("Z" %in% colnames(dr) && any(is.finite(dr$Z))) {
    sigma <- NA_real_
    chi2_stats <- dr$Z^2
  } else {
    bg_thresh <- median(dr$distance, na.rm = TRUE)
    bg_dists <- dr$distance[dr$distance <= bg_thresh]
    sigma <- sd(bg_dists, na.rm = TRUE) + 1e-12
    chi2_stats <- (dr$distance / sigma)^2
  }
  p_values <- pchisq(chi2_stats, df = 1, lower.tail = FALSE)

  # BH correction
  p_adj <- p.adjust(p_values, method = "BH")

  # Update the data frame
  dr$chi2_stat <- round(chi2_stats, 4)
  dr$p.value <- p_values
  dr$p.adj <- p_adj

  # Re-sort by the fold-change-like perturbation score used for ranking.
  # text, then by chi-square evidence.
  if ("FC" %in% colnames(dr)) {
    dr <- dr[order(dr$FC, dr$chi2_stat, decreasing = TRUE), ]
  } else {
    dr <- dr[order(dr$chi2_stat, decreasing = TRUE), ]
  }

  # Save corrected file
  write.table(dr, f, sep = "\t", row.names = FALSE, quote = FALSE)

  n_sig <- sum(dr$p.adj < 0.05, na.rm = TRUE)
  cat(sprintf("  sigma (bg): %.6e\n", sigma))
  cat(sprintf("  Top 5 perturbed: %s\n",
              paste(head(dr$gene, 5), collapse = ", ")))
  cat(sprintf("  Significant genes (FDR<0.05): %d / %d\n", n_sig, nrow(dr)))
  cat(sprintf("  Max chi2: %.2f, min p.adj: %.2e\n",
              max(chi2_stats, na.rm = TRUE), min(p_adj, na.rm = TRUE)))

  # Export top10 for GO enrichment
  top_genes <- dr$gene[1:min(10, nrow(dr))]
  writeLines(top_genes,
             file.path(data_dir, paste0("block29_top10_", pg, "_for_enrichment.txt")))

  summary_rows[[pg]] <- data.frame(
    gene = pg,
    n_tested = nrow(dr),
    sigma_background = sigma,
    max_chi2_stat = max(chi2_stats, na.rm = TRUE),
    min_p_adj = min(p_adj, na.rm = TRUE),
    n_sig_fdr_0_05 = n_sig,
    top10 = paste(top_genes, collapse = ","),
    stringsAsFactors = FALSE
  )
}

if (length(summary_rows) > 0) {
  summary_df <- do.call(rbind, summary_rows)
  write.table(
    summary_df,
    file.path(data_dir, "block29_sctenifoldknk_chisq_summary.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
}

cat("\nDone. Chi-square corrected p-values saved.\n")
