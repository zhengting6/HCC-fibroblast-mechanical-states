# 只重画 Block04 panel D，加 Chi-square + per-state prop.test 统计
suppressPackageStartupMessages({
  library(ggplot2)
  library(data.table)
})

ROOT <- "."
B04 <- file.path(ROOT, "results", "block04_key_cell_state_partition")

state_by_group <- fread(file.path(B04, "data", "block04_state_by_hcc_control_group.tsv"))
state_by_group[, MechanicalState := factor(MechanicalState, levels = c("LMS","MMS","HMS"))]

# Chi-square 整体
sbg_wide <- dcast(state_by_group, MechanicalState ~ disease_group,
                  value.var = "n_cells", fill = 0)
chi_mat <- as.matrix(sbg_wide[, -1])
rownames(chi_mat) <- as.character(sbg_wide$MechanicalState)
chi_res <- chisq.test(chi_mat)
chi_lab <- sprintf("Chi-sq p = %s",
                   ifelse(chi_res$p.value < 0.001,
                          formatC(chi_res$p.value, format = "e", digits = 2),
                          sprintf("%.3f", chi_res$p.value)))

# Per-state prop.test
n_per_grp <- state_by_group[, .(n = sum(n_cells)), by = disease_group]
n_total <- setNames(n_per_grp$n, n_per_grp$disease_group)
prop_lab <- sapply(levels(state_by_group$MechanicalState), function(st) {
  sub <- state_by_group[MechanicalState == st]
  k <- setNames(sub$n_cells, as.character(sub$disease_group))
  for (g in c("Control","HCC")) if (is.na(k[g])) k[g] <- 0
  pt <- suppressWarnings(tryCatch(
    prop.test(c(k["Control"], k["HCC"]),
              c(n_total["Control"], n_total["HCC"])),
    error = function(e) NULL))
  p <- if (is.null(pt)) NA else pt$p.value
  if (is.na(p)) "ns"
  else if (p < 0.0001) "****"
  else if (p < 0.001) "***"
  else if (p < 0.01) "**"
  else if (p < 0.05) "*" else "ns"
})

state_lab_df <- state_by_group[disease_group == "HCC"][order(MechanicalState)]
state_lab_df[, ypos := cumsum(fraction_in_group) - fraction_in_group / 2]
state_lab_df[, sig := prop_lab[as.character(MechanicalState)]]

p_group <- ggplot(state_by_group, aes(disease_group, fraction_in_group,
                                      fill = MechanicalState)) +
  geom_col(position = "fill", color = "white", linewidth = 0.2) +
  geom_text(data = state_lab_df, aes(x = 2.45, y = ypos, label = sig),
            inherit.aes = FALSE, fontface = "bold", size = 5,
            color = "black", hjust = 0) +
  scale_fill_manual(values = c(LMS = "#4C78A8", MMS = "#B8B8B8", HMS = "#C44E52")) +
  scale_x_discrete(expand = expansion(add = c(0.5, 1.2))) +
  theme_classic(base_size = 11) +
  labs(title = "State composition in HCC vs Control",
       subtitle = paste0("Overall ", chi_lab,
                         " | per-state stars = prop.test (Control vs HCC)"),
       x = NULL, y = "Fraction") +
  theme(plot.subtitle = element_text(size = 9, color = "grey30", face = "italic"))

ggsave(file.path(B04, "figures", "Block04_panel_D_HCC_control_state_composition.png"),
       p_group, width = 7, height = 5.5, dpi = 300, bg = "white")
ggsave(file.path(B04, "figures", "Block04_panel_D_HCC_control_state_composition.pdf"),
       p_group, width = 7, height = 5.5, bg = "white")
cat("Done. Chi-sq p =", signif(chi_res$p.value, 3), "\n")
cat("Per-state stars:", paste(names(prop_lab), prop_lab, sep="=", collapse=", "), "\n")
