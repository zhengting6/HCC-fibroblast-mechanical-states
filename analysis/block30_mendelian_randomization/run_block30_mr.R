# Block30: specified-method Mendelian randomization
# Prognostic gene expression eQTLGen blood cis-eQTL -> HCC risk (ieu-b-4953)

find_project_root <- function(start_dir) {
  cur <- normalizePath(start_dir, mustWork = TRUE)
  repeat {
    if (dir.exists(file.path(cur, "analysis")) && dir.exists(file.path(cur, "data"))) {
      return(cur)
    }
    parent <- dirname(cur)
    if (identical(parent, cur)) {
      stop("Could not locate project root from: ", start_dir)
    }
    cur <- parent
  }
}

script_file <- grep("^--file=", commandArgs(FALSE), value = TRUE)
start_dir <- if (length(script_file) == 1) dirname(sub("^--file=", "", script_file)) else getwd()
PROJECT_DIR <- find_project_root(start_dir)
setwd(PROJECT_DIR)

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(cowplot)
  library(grid)
  library(gridExtra)
  library(TwoSampleMR)
  library(MRPRESSO)
})

BD <- "results/block30_mendelian_randomization"
DATA_DIR <- file.path(BD, "data")
FIG_DIR <- file.path(BD, "figures")
dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

prep_script <- file.path(BD, "code", "run_block30_mr_prepare.py")
exposure_file <- file.path(DATA_DIR, "block30_exposure_iv_after_ld_clump.tsv")
outcome_file <- file.path(DATA_DIR, "block30_outcome_iv_from_ieu_b_4953.tsv")

if (!file.exists(exposure_file) || !file.exists(outcome_file)) {
  py <- file.path(PROJECT_DIR, "venv", "bin", "python")
  if (!file.exists(py)) py <- "python3"
  status <- system2(py, prep_script)
  if (!identical(status, 0L)) stop("Python MR input preparation failed.")
}

genes <- fread(file.path(BD, "..", "block15_101_machine_learning", "data", "block15_final_model_features.tsv"))$gene_symbol
exp_raw <- fread(exposure_file)
out_raw <- fread(outcome_file)
exp_raw[, eaf.exposure := as.numeric(eaf.exposure)]

cat("Block30 specified-method TwoSampleMR\n")
cat("Final prognostic genes:", paste(genes, collapse = ", "), "\n")
cat("Exposure IVs:", nrow(exp_raw), "| outcome SNPs:", nrow(out_raw), "\n")
set.seed(3001)

exposure_dat <- format_data(
  as.data.frame(exp_raw),
  type = "exposure",
  snp_col = "SNP",
  beta_col = "beta.exposure",
  se_col = "se.exposure",
  effect_allele_col = "effect_allele.exposure",
  other_allele_col = "other_allele.exposure",
  eaf_col = "eaf.exposure",
  pval_col = "pval.exposure",
  samplesize_col = "samplesize.exposure",
  phenotype_col = "exposure",
  id_col = "id.exposure"
)

outcome_dat <- format_data(
  as.data.frame(out_raw),
  type = "outcome",
  snp_col = "SNP",
  beta_col = "beta.outcome",
  se_col = "se.outcome",
  effect_allele_col = "effect_allele.outcome",
  other_allele_col = "other_allele.outcome",
  eaf_col = "eaf.outcome",
  pval_col = "pval.outcome",
  samplesize_col = "samplesize.outcome",
  phenotype_col = "outcome",
  id_col = "id.outcome"
)

harm <- harmonise_data(exposure_dat, outcome_dat, action = 2)
harm <- as.data.table(harm)
f_stats <- exp_raw[, .(SNP, id.exposure, F_statistic, GeneSymbol, ld_clump_source, ld_clump_r2, ld_clump_window_kb)]
harm <- merge(harm, f_stats, by = c("SNP", "id.exposure"), all.x = TRUE)
out_counts <- unique(out_raw[, .(SNP, ncase.outcome, ncontrol.outcome)])
harm <- merge(harm, out_counts, by = "SNP", all.x = TRUE)
harm[, maf.outcome := pmin(eaf.outcome, 1 - eaf.outcome)]
harm <- harm[mr_keep == TRUE]
harm <- harm[(is.na(maf.outcome) | maf.outcome > 0.01) & F_statistic > 10]

if (nrow(harm) == 0) {
  stop("No harmonised instruments remained after MAF/F filters.")
}

method_list <- c(
  "mr_ivw",
  "mr_egger_regression",
  "mr_weighted_median",
  "mr_simple_mode",
  "mr_weighted_mode"
)
mr_res <- mr(harm, method_list = method_list)
mr_or <- generate_odds_ratios(mr_res)
het <- mr_heterogeneity(harm, method_list = c("mr_ivw", "mr_egger_regression"))
pleio <- mr_pleiotropy_test(harm)
single <- mr_singlesnp(harm)
loo <- mr_leaveoneout(harm)
harm[, r.exposure := get_r_from_bsen(beta.exposure, se.exposure, samplesize.exposure)]
harm[, r.outcome := get_r_from_lor(
  beta.outcome,
  eaf.outcome,
  ncase.outcome,
  ncontrol.outcome,
  prevalence = unique(ncase.outcome / (ncase.outcome + ncontrol.outcome))[1],
  model = "logit",
  correction = FALSE
)]
fwrite(harm, file.path(DATA_DIR, "block30_harmonised_data.tsv"), sep = "\t")
steiger <- tryCatch(directionality_test(harm), error = function(e) {
  data.frame(error = conditionMessage(e), stringsAsFactors = FALSE)
})

run_presso <- function(d) {
  gene <- unique(d$id.exposure)[1]
  if (nrow(d) < 4) {
    return(data.table(id.exposure = gene, nsnp = nrow(d), global_p = NA_real_,
                      distortion_p = NA_real_, outlier_count = NA_integer_,
                      status = "skipped_nsnp_lt4", error = ""))
  }
  tryCatch({
    res <- mr_presso(
      BetaOutcome = "beta.outcome",
      BetaExposure = "beta.exposure",
      SdOutcome = "se.outcome",
      SdExposure = "se.exposure",
      OUTLIERtest = TRUE,
      DISTORTIONtest = TRUE,
      data = as.data.frame(d),
      NbDistribution = 1000,
      SignifThreshold = 0.05
    )
    global_p <- res[["MR-PRESSO results"]][["Global Test"]][["Pvalue"]]
    distortion <- res[["MR-PRESSO results"]][["Distortion Test"]]
    distortion_p <- if (is.null(distortion)) NA_real_ else distortion[["Pvalue"]]
    outlier <- res[["MR-PRESSO results"]][["Outlier Test"]]
    outlier_count <- if (is.null(outlier)) 0L else sum(outlier$Pvalue < 0.05, na.rm = TRUE)
    data.table(id.exposure = gene, nsnp = nrow(d), global_p = as.numeric(global_p),
               distortion_p = as.numeric(distortion_p), outlier_count = outlier_count,
               status = "ok", error = "")
  }, error = function(e) {
    data.table(id.exposure = gene, nsnp = nrow(d), global_p = NA_real_,
               distortion_p = NA_real_, outlier_count = NA_integer_,
               status = "error", error = conditionMessage(e))
  })
}
presso <- rbindlist(lapply(split(harm, harm$id.exposure), run_presso), fill = TRUE)

fwrite(mr_res, file.path(DATA_DIR, "block30_mr_results.tsv"), sep = "\t")
fwrite(mr_or, file.path(DATA_DIR, "block30_mr_results_or.tsv"), sep = "\t")
fwrite(het, file.path(DATA_DIR, "block30_heterogeneity.tsv"), sep = "\t")
fwrite(pleio, file.path(DATA_DIR, "block30_pleiotropy_egger_intercept.tsv"), sep = "\t")
fwrite(single, file.path(DATA_DIR, "block30_single_snp.tsv"), sep = "\t")
fwrite(loo, file.path(DATA_DIR, "block30_leave_one_out.tsv"), sep = "\t")
fwrite(steiger, file.path(DATA_DIR, "block30_steiger.tsv"), sep = "\t")
fwrite(presso, file.path(DATA_DIR, "block30_mrpresso_summary.tsv"), sep = "\t")

theme_block30 <- function(base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1),
      axis.text = element_text(color = "black"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      legend.position = "bottom"
    )
}

palette_gene <- c(VEGFA = "#B2182B", RAC1 = "#2166AC", PLOD1 = "#4D9221", LAMB1 = "#762A83")
fmt_p <- function(x) {
  ifelse(
    is.na(x),
    "NA",
    ifelse(
      x == 0,
      "<1e-300",
      ifelse(x < 0.001, formatC(x, format = "e", digits = 2), sprintf("%.3f", x))
    )
  )
}
fmt_num <- function(x, digits = 3) {
  ifelse(is.na(x), "NA", sprintf(paste0("%.", digits, "f"), x))
}
table_theme <- ttheme_minimal(
  base_size = 8,
  core = list(fg_params = list(hjust = 0, x = 0.02), padding = unit(c(2.5, 2.5), "mm")),
  colhead = list(fg_params = list(fontface = "bold", hjust = 0, x = 0.02),
                 padding = unit(c(3, 2.5), "mm"))
)

mr_or_dt <- as.data.table(mr_or)
instrument_summary <- fread(file.path(DATA_DIR, "block30_instrument_summary.tsv"))
clump_count_col <- if ("after_ld_clump" %in% names(instrument_summary)) "after_ld_clump" else "after_ensembl_ld_clump"
ivw <- mr_or_dt[method == "Inverse variance weighted"]
count_dt <- harm[, .(nsnp = uniqueN(SNP), mean_F = mean(F_statistic, na.rm = TRUE)), by = id.exposure]
count_dt[, id.exposure := factor(id.exposure, levels = genes[genes %in% id.exposure])]
no_iv_genes <- instrument_summary[get(clump_count_col) == 0, gene]

method_order <- c("MR Egger", "Weighted median", "Inverse variance weighted", "Simple mode", "Weighted mode")
forest_dt <- mr_or_dt[order(match(id.exposure, genes), match(method, method_order))]
forest_dt <- forest_dt[!is.na(or) & !is.na(or_lci95) & !is.na(or_uci95)]
forest_dt[, row_id := rev(seq_len(.N))]
forest_dt[, exposure_label := id.exposure]
forest_left <- forest_dt[, .(
  Exposure = exposure_label,
  Method = method,
  nSNP = nsnp,
  P_value = fmt_p(pval)
)]
forest_right <- forest_dt[, .(`OR (95% CI)` = sprintf("%.4f (%.4f - %.4f)", or, or_lci95, or_uci95))]
forest_left_grob <- tableGrob(forest_left, rows = NULL, theme = table_theme)
forest_right_grob <- tableGrob(forest_right, rows = NULL, theme = table_theme)

x_low <- min(forest_dt$or_lci95, 1, na.rm = TRUE)
x_high <- max(forest_dt$or_uci95, 1, na.rm = TRUE)
x_pad <- max(abs(c(x_low, x_high) - 1), 0.01)
p_forest <- ggplot(forest_dt, aes(or, row_id, color = id.exposure)) +
  geom_vline(xintercept = 1, linetype = 2, color = "grey55") +
  geom_errorbar(aes(xmin = or_lci95, xmax = or_uci95), orientation = "y", width = 0.18, linewidth = 0.7) +
  geom_point(size = 2.1) +
  scale_color_manual(values = palette_gene, guide = "none") +
  coord_cartesian(xlim = c(1 - x_pad, 1 + x_pad)) +
  labs(title = "A  MR method forest plot", x = "OR", y = NULL) +
  theme_block30(9) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), plot.title = element_text(hjust = 0))
forest_panel <- plot_grid(
  forest_left_grob,
  p_forest,
  forest_right_grob,
  nrow = 1,
  rel_widths = c(0.43, 0.37, 0.20)
)

scatter_dt <- copy(harm)
scatter_dt[, id.exposure := factor(id.exposure, levels = genes[genes %in% id.exposure])]
mr_plot <- as.data.table(mr_res)
xrange_dt <- scatter_dt[, .(x_min = min(beta.exposure), x_max = max(beta.exposure)), by = id.exposure]
line_dt <- merge(mr_plot[, .(id.exposure, method, slope = b)], xrange_dt, by = "id.exposure", all.x = TRUE)
egger_intercepts <- as.data.table(pleio)[, .(id.exposure, egger_intercept)]
line_dt <- merge(line_dt, egger_intercepts, by = "id.exposure", all.x = TRUE)
line_dt[, intercept := fifelse(method == "MR Egger", egger_intercept, 0)]
line_dt[, `:=`(y_min = intercept + slope * x_min, y_max = intercept + slope * x_max)]
method_cols <- c(
  "Inverse variance weighted" = "#1F77B4",
  "MR Egger" = "#D62728",
  "Weighted median" = "#2CA02C",
  "Simple mode" = "#9467BD",
  "Weighted mode" = "#FF7F0E"
)
p_scatter <- ggplot(scatter_dt, aes(beta.exposure, beta.outcome)) +
  geom_hline(yintercept = 0, color = "grey82", linewidth = 0.35) +
  geom_vline(xintercept = 0, color = "grey82", linewidth = 0.35) +
  geom_point(aes(color = id.exposure), alpha = 0.8, size = 1.5, show.legend = FALSE) +
  geom_segment(
    data = line_dt,
    aes(x = x_min, y = y_min, xend = x_max, yend = y_max, color = method),
    linewidth = 0.65,
    inherit.aes = FALSE
  ) +
  facet_wrap(~id.exposure, scales = "free", nrow = 1) +
  scale_color_manual(values = c(palette_gene, method_cols), name = "MR Test") +
  labs(title = "B  Scatter plot", x = "SNP effect on exposure", y = "SNP effect on HCC risk") +
  theme_block30(8)

main_gene <- as.character(count_dt[which.max(nsnp), id.exposure])
single_dt <- as.data.table(single)
single_main <- single_dt[id.exposure == main_gene]
single_main[, is_all := grepl("^All", SNP)]
single_main[, SNP_plot := factor(SNP, levels = rev(SNP))]
p_single <- ggplot(single_main, aes(b, SNP_plot)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey55") +
  geom_errorbar(aes(xmin = b - 1.96 * se, xmax = b + 1.96 * se, color = is_all),
                orientation = "y", width = 0.15, linewidth = 0.55, na.rm = TRUE) +
  geom_point(aes(color = is_all), size = 1.4, na.rm = TRUE) +
  scale_color_manual(values = c(`FALSE` = "black", `TRUE` = "#B2182B"), guide = "none") +
  labs(title = paste0("C  Single-SNP MR (", main_gene, ")"), x = "MR effect size", y = NULL) +
  theme_block30(7)

funnel_dt <- single_dt[!grepl("^All", SNP)]
p_funnel <- ggplot(funnel_dt, aes(b, 1 / se, color = id.exposure)) +
  geom_point(size = 1.4, alpha = 0.75) +
  geom_vline(data = mr_or_dt[method == "Inverse variance weighted"], aes(xintercept = b, color = id.exposure),
             linewidth = 0.45, alpha = 0.8, show.legend = FALSE) +
  scale_color_manual(values = palette_gene, name = "Exposure") +
  labs(title = "D  Funnel plot", x = "MR effect size", y = "1 / SE") +
  theme_block30(8)

het_dt <- as.data.table(het)
pleio_dt <- as.data.table(pleio)
sensitivity_dt <- merge(
  het_dt[method == "Inverse variance weighted", .(id.exposure, IVs = Q_df + 1, Q = fmt_num(Q, 3), `Q p` = fmt_p(Q_pval))],
  pleio_dt[, .(id.exposure, `Egger intercept` = fmt_num(egger_intercept, 6), `Egger p` = fmt_p(pval))],
  by = "id.exposure",
  all = TRUE
)
sensitivity_dt <- merge(
  sensitivity_dt,
  presso[, .(id.exposure, `MR-PRESSO p` = fmt_p(global_p), Outliers = fifelse(is.na(outlier_count), "NA", as.character(outlier_count)))],
  by = "id.exposure",
  all = TRUE
)
setnames(sensitivity_dt, "id.exposure", "Exposure")
if (length(no_iv_genes) > 0) {
  sensitivity_dt <- rbind(
    sensitivity_dt,
    data.table(
      Exposure = no_iv_genes,
      IVs = 0,
      Q = "NA",
      `Q p` = "NA",
      `Egger intercept` = "NA",
      `Egger p` = "NA",
      `MR-PRESSO p` = "NA",
      Outliers = "no IV"
    ),
    fill = TRUE
  )
}
sensitivity_dt <- sensitivity_dt[order(match(Exposure, genes))]
sensitivity_grob <- tableGrob(sensitivity_dt, rows = NULL, theme = table_theme)
sensitivity_panel <- ggdraw() +
  draw_label("E  Heterogeneity and pleiotropy tests", x = 0.01, y = 0.98, hjust = 0,
             vjust = 1, fontface = "bold", size = 11) +
  draw_grob(sensitivity_grob, x = 0.00, y = 0.00, width = 1, height = 0.88)

loo_dt <- as.data.table(loo)
loo_main <- loo_dt[id.exposure == main_gene]
loo_main[, SNP_plot := factor(SNP, levels = rev(SNP))]
p_loo <- ggplot(loo_main, aes(b, SNP_plot)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey55") +
  geom_errorbar(aes(xmin = b - 1.96 * se, xmax = b + 1.96 * se),
                orientation = "y", width = 0.15, color = "grey35", linewidth = 0.5, na.rm = TRUE) +
  geom_point(size = 1.3, color = "black", na.rm = TRUE) +
  labs(title = paste0("F  Leave-one-out (", main_gene, ")"), x = "IVW effect after removing SNP", y = NULL) +
  theme_block30(7)

steiger_dt <- as.data.table(steiger)
steiger_table <- steiger_dt[, .(
  Exposure = id.exposure,
  `r2 exp` = fmt_num(snp_r2.exposure, 4),
  `r2 out` = fmt_num(snp_r2.outcome, 4),
  `correct direction` = as.character(correct_causal_direction),
  `Steiger p` = fmt_p(steiger_pval)
)]
if (length(no_iv_genes) > 0) {
  steiger_table <- rbind(
    steiger_table,
    data.table(
      Exposure = no_iv_genes,
      `r2 exp` = "NA",
      `r2 out` = "NA",
      `correct direction` = "no IV",
      `Steiger p` = "NA"
    ),
    fill = TRUE
  )
}
steiger_table <- steiger_table[order(match(Exposure, genes))]
steiger_grob <- tableGrob(steiger_table, rows = NULL, theme = table_theme)
steiger_panel <- ggdraw() +
  draw_label("G  Steiger directionality", x = 0.01, y = 0.98, hjust = 0,
             vjust = 1, fontface = "bold", size = 11) +
  draw_grob(steiger_grob, x = 0.00, y = 0.00, width = 1, height = 0.88)

middle_panel <- plot_grid(p_scatter, p_single, p_funnel, nrow = 1, rel_widths = c(0.38, 0.34, 0.28))
bottom_panel <- plot_grid(sensitivity_panel, p_loo, steiger_panel, nrow = 1, rel_widths = c(0.40, 0.32, 0.28))
panel <- plot_grid(forest_panel, middle_panel, bottom_panel, ncol = 1, rel_heights = c(1.15, 1, 0.9))
ggsave(file.path(FIG_DIR, "Block30_master_figure.png"), panel, width = 20, height = 16, dpi = 400, bg = "white")
ggsave(file.path(FIG_DIR, "Block30_master_figure.pdf"), panel, width = 20, height = 16, bg = "white")
invisible(file.copy(file.path(FIG_DIR, "Block30_master_figure.png"), file.path(FIG_DIR, "Block30_master_clean.png"), overwrite = TRUE))
invisible(file.copy(file.path(FIG_DIR, "Block30_master_figure.pdf"), file.path(FIG_DIR, "Block30_master_clean.pdf"), overwrite = TRUE))

save_panel <- function(plot_obj, basename, width, height) {
  ggsave(file.path(FIG_DIR, paste0(basename, ".png")), plot_obj, width = width, height = height, dpi = 400, bg = "white")
  ggsave(file.path(FIG_DIR, paste0(basename, ".pdf")), plot_obj, width = width, height = height, bg = "white")
}
save_panel(forest_panel, "Block30_panel_A_OR_forest", 14.5, 6.0)
save_panel(p_scatter, "Block30_panel_B_scatter", 11.5, 4.2)
save_panel(p_single, "Block30_panel_C_single_snp", 7.0, 6.4)
save_panel(p_funnel, "Block30_panel_D_funnel", 6.6, 5.2)
save_panel(sensitivity_panel, "Block30_panel_E_sensitivity_table", 9.5, 4.8)
save_panel(p_loo, "Block30_panel_F_leave_one_out", 7.2, 6.4)
save_panel(steiger_panel, "Block30_panel_G_steiger_directionality", 8.2, 4.6)
invisible(file.copy(file.path(FIG_DIR, "Block30_panel_E_sensitivity_table.png"), file.path(FIG_DIR, "Block30_panel_C_sensitivity_table.png"), overwrite = TRUE))
invisible(file.copy(file.path(FIG_DIR, "Block30_panel_E_sensitivity_table.pdf"), file.path(FIG_DIR, "Block30_panel_C_sensitivity_table.pdf"), overwrite = TRUE))
invisible(file.copy(file.path(FIG_DIR, "Block30_panel_F_leave_one_out.png"), file.path(FIG_DIR, "Block30_panel_D_leave_one_out.png"), overwrite = TRUE))
invisible(file.copy(file.path(FIG_DIR, "Block30_panel_F_leave_one_out.pdf"), file.path(FIG_DIR, "Block30_panel_D_leave_one_out.pdf"), overwrite = TRUE))

sink(file.path(BD, "summary.txt"))
cat("method\tTwo-sample MR using eQTLGen Phase I blood cis-eQTL exposure and local ieu-b-4953 HCC GWAS VCF outcome\n")
cat("analysis_requirements\tTwoSampleMR; IV P<5e-8; F>10; MAF>1%; harmonise; IVW/MR Egger/weighted median/simple mode/weighted mode; heterogeneity; MR-Egger/MR-PRESSO pleiotropy; leave-one-out; Steiger\n")
cat("final_prognostic_genes\t", paste(genes, collapse = ","), "\n", sep = "")
cat("exposure_source\teQTLGen MOLGENIS API https://eqtlgen.molgeniscloud.org/api/v2/eqtlgen_v2_cis_eqtl\n")
cat("outcome_source\t", file.path(PROJECT_DIR, "data/gwas/ieu-b-4953.vcf.gz"), "\n", sep = "")
ld_summary <- unique(harm[, .(ld_clump_source, ld_clump_r2, ld_clump_window_kb)])
cat("ld_clump\t")
cat(paste(sprintf("%s r2=%s window=%skb", ld_summary$ld_clump_source, ld_summary$ld_clump_r2, ld_summary$ld_clump_window_kb), collapse = "; "))
cat("\n")
if (any(ld_summary$ld_clump_window_kb < 10000)) {
  cat("ld_clump_note\tWARNING: the prespecified target is r2=0.001 and kb=10000; this run used a fallback LD window because the local PLINK/1000G EUR reference was unavailable or incomplete and the OpenGWAS API requires JWT.\n")
}
if (length(no_iv_genes) > 0) {
  cat("no_eligible_iv_genes\t", paste(no_iv_genes, collapse = ","), "\n", sep = "")
}
cat("instrument_counts\n")
print(as.data.frame(instrument_summary))
cat("harmonised_counts\n")
print(count_dt)
cat("ivw_results\n")
print(ivw[, .(id.exposure, nsnp, b, se, pval, or, or_lci95, or_uci95)])
cat("mrpresso\n")
print(presso)
cat("figure\t", file.path(PROJECT_DIR, FIG_DIR, "Block30_master_figure.png"), "\n", sep = "")
cat("individual_panels\tBlock30_panel_A_OR_forest.png/.pdf,Block30_panel_B_scatter.png/.pdf,Block30_panel_C_single_snp.png/.pdf,Block30_panel_D_funnel.png/.pdf,Block30_panel_E_sensitivity_table.png/.pdf,Block30_panel_F_leave_one_out.png/.pdf,Block30_panel_G_steiger_directionality.png/.pdf\n")
sink()

cat("Block30 complete\n")
cat("Figure:", file.path(FIG_DIR, "Block30_master_figure.png"), "\n")
