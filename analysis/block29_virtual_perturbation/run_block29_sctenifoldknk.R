#!/usr/bin/env Rscript
# Block29: scTenifoldKnk — Tensor-decomposition scGRN + Pseudo-KO
# ================================================================
# Uses dosorio/scTenifoldKnk v1.0.3 for proper tensor decomposition GRN.
# Reads pre-extracted count submatrix. Outputs the full perturbation list for
# every Block15 prognostic gene; top10 enrichment inputs are derived later
# after chi-square p-value correction.

suppressPackageStartupMessages({
  library(scTenifoldKnk)
})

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
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

PG <- read.delim(
  "results/block15_101_machine_learning/data/block15_final_model_features.tsv",
  stringsAsFactors = FALSE
)$gene_symbol

cat(paste0(rep("=", 60), collapse = ""), "\n")
cat("Block29: scTenifoldKnk — Tensor Decomposition + Pseudo-KO\n")
cat(paste0(rep("=", 60), collapse = ""), "\n")

# ---- 1. Load pre-extracted count matrix ----
cat("\n[1] Loading count submatrix...\n")
cnt_mat <- as.matrix(read.table(
  file.path(data_dir, "block29_count_submatrix.tsv"),
  header = TRUE, row.names = 1, sep = "\t", check.names = FALSE
))
cat(sprintf("    %d genes x %d cells\n", nrow(cnt_mat), ncol(cnt_mat)))

# Check PGs
pg_found <- PG[PG %in% rownames(cnt_mat)]
cat(sprintf("    Prognostic genes found: %s\n", paste(pg_found, collapse = ", ")))
if (length(pg_found) == 0) {
  cat("ERROR: No prognostic genes in matrix!\n")
  quit(status = 1)
}

# Remove zero-count genes
row_sums <- rowSums(cnt_mat)
cnt_mat <- cnt_mat[row_sums > 0, ]
cat(sprintf("    After filtering: %d genes\n", nrow(cnt_mat)))

# ---- 2. Run scTenifoldKnk per PG ----
cat("\n[2] Running scTenifoldKnk pseudo-knockout...\n")

all_top10 <- list()

for (pg in pg_found) {
  cat(sprintf("\n    === %s ===\n", pg))

  result <- tryCatch({
    scTenifoldKnk(
      countMatrix = cnt_mat,
      gKO = pg,
      qc = FALSE,
      nc_nNet = 5,
      nc_nCells = 300,
      nc_nComp = 3,
      nc_scaleScores = TRUE,
      nc_symmetric = FALSE
    )
  }, error = function(e) {
    cat(sprintf("    ERROR: %s\n", e$message))
    return(NULL)
  })

  if (is.null(result)) next

  # Extract perturbation results (scTenifoldKnk returns $diffRegulation data.frame)
  if ("diffRegulation" %in% names(result)) {
    dr <- result$diffRegulation
    # Columns: gene, distance, Z, FC, p.value, p.adj
    # Sort by fold-change-like perturbation score and distance. The analysis
    # ranks genes by the fold change of projection distance between the
    # two mapped scGRNs.
    dr <- dr[order(dr$FC, dr$distance, decreasing = TRUE), ]
    # Exclude the KO gene itself
    dr <- dr[dr$gene != pg, ]

    all_top10[[pg]] <- dr[1:min(10, nrow(dr)), ]

    # Save the full perturbation list, not only the top genes. The subsequent
    # chi-square correction and enrichment input generation operate on this
    # complete tested list.
    write.table(dr[, c("gene", "distance", "Z", "FC", "p.value", "p.adj")],
                file.path(data_dir, paste0("block29_sctenifoldknk_", pg, "_perturbed_genes.tsv")),
                sep = "\t", row.names = FALSE, quote = FALSE)

    n_sig <- sum(dr$p.adj < 0.05)
    cat(sprintf("      Top5: %s\n", paste(head(dr$gene, 5), collapse = ", ")))
    cat(sprintf("      Sig genes (FDR<0.05): %d / %d\n", n_sig, nrow(dr)))
  }
}

# ---- 3. Save summary ----
cat("\n[3] Writing summary...\n")
sink(file.path(out_dir, "summary_sctenifoldknk.txt"))
cat("method\tscTenifoldKnk v1.0.3 (dosorio/scTenifoldKnk) — tensor decomposition scGRN\n")
cat("n_genes\t", nrow(cnt_mat), "\n")
cat("n_cells\t", ncol(cnt_mat), "\n")
cat("final_prognostic_genes\t", paste(PG, collapse = ","), "\n")
cat("n_networks\t5\n")
cat("n_cells_per_network\t300\n")
cat("n_tensor_components\t3\n")
cat("n_pca_components\t30\n")
for (pg in names(all_top10)) {
  top <- all_top10[[pg]]
  cat(sprintf("st_%s_top5\t%s\n", pg, paste(head(top$gene, 5), collapse = ",")))
  full <- read.table(
    file.path(data_dir, paste0("block29_sctenifoldknk_", pg, "_perturbed_genes.tsv")),
    header = TRUE, sep = "\t", stringsAsFactors = FALSE
  )
  cat(sprintf("st_%s_n_tested\t%d\n", pg, nrow(full)))
  cat(sprintf("st_%s_n_sig_original_fdr\t%d\n", pg, sum(full$p.adj < 0.05)))
}
sink()

cat("\nDone.\n")
