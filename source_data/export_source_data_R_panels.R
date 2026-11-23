# Export the exact data plotted in the R-drawn main-figure panels (Figures 3, 6, 8)
# for the computational Source Data workbook.
# Each figure script is run from a temporary copy whose figure output and
# "panels_moved_from_main" output are redirected to a temp dir, so nothing in
# the repository outputs are overwritten. Data are taken from the ggplot objects
# (plot$data) or from the tables those plots are built from.
suppressPackageStartupMessages(library(data.table))
ROOT <- normalizePath(Sys.getenv("LIHC_ROOT", "."), mustWork = TRUE)
CODE <- file.path(ROOT, "figures", "code_main_figures")
TMP  <- file.path(tempdir(), "nc_source_data"); dir.create(file.path(TMP, "out"), recursive = TRUE, showWarnings = FALSE)
CSV  <- Sys.getenv("SOURCE_DATA_CSV", file.path(ROOT, "source_data", "csv_R"))
dir.create(CSV, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(LIHC_ROOT = ROOT, NC_FINAL_OUT = file.path(TMP, "out"), NC_FINAL_CODE_DIR = CODE)

run_fig <- function(n) {
  src <- readLines(file.path(CODE, sprintf("Figure%d_source.R", n)))
  src <- gsub('file.path\\((PKG|PACKAGE), "supplementary_figures", "panels_moved_from_main"\\)',
              sprintf('"%s"', file.path(TMP, "moved")), src)
  f <- file.path(TMP, sprintf("F%d.R", n)); writeLines(src, f)
  env <- new.env(); suppressMessages(suppressWarnings(sys.source(f, envir = env))); env
}
clean <- function(d) {
  d <- as.data.table(d)
  keep <- names(d)[!vapply(d, is.list, logical(1))]
  d[, ..keep]
}
w <- function(d, name) fwrite(clean(d), file.path(CSV, paste0(name, ".csv")))

e3 <- run_fig(3)
w(e3$wt,       "Fig3a")
w(e3$p_b$data, "Fig3b")
w(e3$p_c$data, "Fig3c")
w(e3$p_d$data, "Fig3d")

e6 <- run_fig(6)
w(e6$p_a$data, "Fig6a"); w(e6$p_b$data, "Fig6b"); w(e6$roc, "Fig6c"); w(e6$p_d$data, "Fig6d")
hl <- copy(as.data.table(e6$heat_long))[, .(pathway, sample_id = sample, GSVA_z = value)]
w(merge(hl, e6$risk_ann, by = "sample_id", all.x = TRUE), "Fig6e")
w(e6$p_f$data, "Fig6f"); w(e6$p_h$data, "Fig6g"); w(e6$tip, "Fig6h")

e8 <- run_fig(8)
w(e8$p_a$data, "Fig8a"); w(e8$p_b$data, "Fig8b"); w(e8$p_d$data, "Fig8c")
w(e8$plip, "Fig8d"); w(e8$p_md$data, "Fig8e")
cat("R panel source data written to", CSV, "\n")
