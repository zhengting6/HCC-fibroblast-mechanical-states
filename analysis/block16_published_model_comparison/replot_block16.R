#!/usr/bin/env Rscript
# Replot Block16: published model C-index comparison.
# Reads precomputed TSVs in data/. Does NOT recompute any analyses.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(data.table)
  library(scales)
})

find_project_root <- function() {
  d <- tryCatch({
    args <- commandArgs(trailingOnly = FALSE)
    file_arg <- args[grep("^--file=", args)]
    if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1])))
    else getwd()
  }, error = function(e) getwd())
  for (i in 1:10) {
    if (dir.exists(file.path(d, "analysis")) && dir.exists(file.path(d, "data"))) return(d)
    parent <- dirname(d)
    if (parent == d) break
    d <- parent
  }
  stop("Cannot find project root")
}
PROJECT_ROOT <- find_project_root()
setwd(PROJECT_ROOT)

block_dir <- file.path(PROJECT_ROOT, "results", "block16_published_model_comparison")
data_dir  <- file.path(block_dir, "data")
fig_dir   <- file.path(block_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

comp    <- fread(file.path(data_dir, "block16_model_comparison.tsv"))
lit_val <- fread(file.path(data_dir, "block16_lirijp_literature_validation_reference.tsv"))

THIS_STUDY <- "ThisStudy"
HL  <- "#d7263d"
PUB <- "#1f4e79"

theme_clean <- theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 11),
        panel.grid.major.x = element_line(color = "#eeeeee", linewidth = 0.4),
        axis.title = element_text(size = 10))

# ---------- Panel A: TCGA-LIHC C-index across all signatures ----------
panel_A <- function() {
  d <- comp[!is.na(tcga_lihc_cindex)]
  d[, tcga_lihc_cindex := as.numeric(tcga_lihc_cindex)]
  d <- d[order(tcga_lihc_cindex)]
  d[, signature_label := factor(signature_label, levels = signature_label)]
  d[, fill_col := ifelse(signature_code == THIS_STUDY, HL, PUB)]
  d[, lab := sprintf("%.3f", tcga_lihc_cindex)]
  ggplot(d, aes(x = tcga_lihc_cindex, y = signature_label, fill = fill_col)) +
    geom_col(width = 0.72, color = "black", linewidth = 0.25) +
    geom_text(aes(label = lab,
                  color = ifelse(signature_code == THIS_STUDY, HL, "black"),
                  fontface = ifelse(signature_code == THIS_STUDY, "bold", "plain")),
              hjust = -0.1, size = 2.8) +
    scale_fill_identity() + scale_color_identity() +
    geom_vline(xintercept = 0.5, linetype = "dotted", color = "grey50") +
    scale_x_continuous(limits = c(0.45, max(d$tcga_lihc_cindex) * 1.10),
                       oob = scales::oob_keep,
                       expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(xlim = c(0.45, max(d$tcga_lihc_cindex) * 1.10)) +
    labs(title = "A. TCGA-LIHC C-index: this study vs published signatures",
         x = "TCGA-LIHC C-index", y = NULL) +
    theme_clean
}

# ---------- Panel B: validation cohort C-index ----------
panel_B <- function() {
  pub <- lit_val[!is.na(published_validation_cindex)]
  pub[, cindex := as.numeric(published_validation_cindex)]
  pub[, lab_full := paste0(signature_label, " (", published_validation_cohort, ")")]
  pub[, fill_col := PUB]

  this_row <- comp[signature_code == THIS_STUDY][1]
  this_val <- as.numeric(this_row$this_study_validation_cindex_not_ranked)
  this_coh <- this_row$this_study_validation_cohort
  if (is.na(this_coh) || this_coh == "") this_coh <- "GSE14520"

  this_df <- data.table(
    lab_full = paste0("Mechanical-ML (this study) (", this_coh, ")"),
    cindex   = this_val,
    fill_col = HL
  )
  d <- rbind(pub[, .(lab_full, cindex, fill_col)], this_df)
  d <- d[order(cindex)]
  d[, lab_full := factor(lab_full, levels = lab_full)]
  d[, txt := sprintf("%.3f", cindex)]
  ggplot(d, aes(x = cindex, y = lab_full, fill = fill_col)) +
    geom_col(width = 0.72, color = "black", linewidth = 0.25) +
    geom_text(aes(label = txt,
                  color = ifelse(fill_col == HL, HL, "black"),
                  fontface = ifelse(fill_col == HL, "bold", "plain")),
              hjust = -0.1, size = 2.8) +
    scale_fill_identity() + scale_color_identity() +
    geom_vline(xintercept = 0.5, linetype = "dotted", color = "grey50") +
    scale_x_continuous(limits = c(0.45, max(d$cindex) * 1.10),
                       oob = scales::oob_keep,
                       expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(xlim = c(0.45, max(d$cindex) * 1.10)) +
    labs(title = "B. Validation cohort C-index (this study GSE14520 vs published LIRI-JP)",
         x = "Validation C-index", y = NULL) +
    theme_clean
}

# ---------- Panel C: Rank ordering on TCGA-LIHC ----------
panel_C <- function() {
  d <- comp[!is.na(tcga_lihc_cindex)]
  d[, tcga_lihc_cindex := as.numeric(tcga_lihc_cindex)]
  d <- d[order(-tcga_lihc_cindex)]
  d[, rank := seq_len(.N)]
  d[, col := ifelse(signature_code == THIS_STUDY, HL, "#888888")]
  d[, face := ifelse(signature_code == THIS_STUDY, "bold", "plain")]
  ggplot(d, aes(x = rank, y = tcga_lihc_cindex)) +
    geom_line(color = "#bbbbbb", linewidth = 0.6) +
    geom_point(aes(color = col), size = 3) +
    geom_text(aes(label = signature_label, color = col, fontface = face),
              vjust = -1.1, size = 2.6, angle = 30, hjust = 0) +
    scale_color_identity() +
    scale_x_continuous(breaks = d$rank,
                       limits = c(0.5, max(d$rank) + 1.5)) +
    scale_y_continuous(limits = c(min(d$tcga_lihc_cindex) - 0.03,
                                   max(d$tcga_lihc_cindex) + 0.05)) +
    labs(title = "C. Rank ordering on TCGA-LIHC (1 = best)",
         x = "Rank", y = "TCGA-LIHC C-index") +
    theme_clean
}

# ---------- Save individuals ----------
save_panel <- function(plt, name, w, h) {
  ggsave(file.path(fig_dir, paste0("Block16_panel_", name, ".png")),
         plt, width = w, height = h, dpi = 600, bg = "white")
  ggsave(file.path(fig_dir, paste0("Block16_panel_", name, ".pdf")),
         plt, width = w, height = h, bg = "white")
  message("  wrote Block16_panel_", name, ".png/pdf")
}

pA <- panel_A(); pB <- panel_B(); pC <- panel_C()
save_panel(pA, "A_TCGA_cindex_comparison",     9.0, 5.0)
save_panel(pB, "B_validation_cohort_comparison", 9.5, 5.0)
save_panel(pC, "C_rank_ordering",              9.0, 5.0)

# ---------- Master figure: A + B + C ----------
top    <- plot_grid(pA, pB, ncol = 2, rel_widths = c(1, 1.05))
master <- plot_grid(top, pC, ncol = 1, rel_heights = c(1, 0.85))
master <- ggdraw() +
  draw_label("Block 16 - Comparison against published HCC prognostic signatures",
             fontface = "bold", size = 13, x = 0.5, y = 0.985) +
  draw_plot(master, y = 0, height = 0.96)

ggsave(file.path(fig_dir, "Block16_master_clean.png"),
       master, width = 16, height = 11, dpi = 600, bg = "white")
ggsave(file.path(fig_dir, "Block16_master_clean.pdf"),
       master, width = 16, height = 11, bg = "white")
message("wrote Block16_master_clean.png/pdf")
message("Done.")
