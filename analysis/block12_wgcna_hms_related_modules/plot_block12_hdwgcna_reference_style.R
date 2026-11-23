options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(magick)
})

find_project_root <- function() {
  starts <- c(Sys.getenv("LIHC_PROJECT_ROOT", ""), getwd())
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    starts <- c(sub("^--file=", "", file_arg[[1]]), starts)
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
out_dir <- file.path(project_root, "results", "block12_wgcna_hms_related_modules")
fig_dir <- file.path(out_dir, "figures")
tmp_dir <- file.path(fig_dir, "reference_style_parts")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)

wgcna_name <- "block12_hdWGCNA_HMS"
obj <- readRDS(file.path(out_dir, "data", "block12_hdWGCNA_fibroblast_seurat_object.rds"))
DefaultAssay(obj) <- "RNA"
module_stats <- fread(file.path(out_dir, "data", "block12_hdWGCNA_module_HMS_enrichment.tsv"), data.table = FALSE)
modules <- GetModules(obj, wgcna_name = wgcna_name)
power_table <- GetPowerTable(obj, wgcna_name = wgcna_name)
module_scores <- GetModuleScores(obj, wgcna_name = wgcna_name)

hms_modules <- module_stats$module[module_stats$hms_related %in% TRUE]
modules_by_size <- modules %>%
  filter(module != "grey") %>%
  dplyr::count(module, name = "n_genes") %>%
  arrange(desc(n_genes)) %>%
  pull(module)
display_modules <- unique(c(hms_modules, setdiff(modules_by_size, hms_modules)))
display_modules <- display_modules[display_modules %in% colnames(module_scores)]
display_modules <- head(display_modules, 5)

selected_power <- power_table$Power[which(power_table$SFT.R.sq >= 0.8)[1]]
if (is.na(selected_power)) selected_power <- power_table$Power[which.max(power_table$SFT.R.sq)]

module_color_values <- c(
  turquoise = "#40D7CB", black = "#111111", green = "#23D923", red = "#ED1C18",
  brown = "#A52A2A", blue = "#1024F5", yellow = "#F4E900", purple = "#A020F0",
  magenta = "#FF00FF", greenyellow = "#ADFF2F", pink = "#FFC0CB", salmon = "#FA8072",
  cyan = "#00D4D4", midnightblue = "#191970", tan = "#D2B48C", lightcyan = "#D5FFFF"
)
module_color <- function(module) {
  ifelse(module %in% names(module_color_values), module_color_values[module], "#777777")
}

base_theme <- theme_classic(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
    axis.title = element_text(size = 8.5),
    axis.text = element_text(size = 7.5, color = "#202020"),
    axis.line = element_line(linewidth = 0.35),
    axis.ticks = element_line(linewidth = 0.25),
    legend.title = element_text(size = 8.2),
    legend.text = element_text(size = 7.5),
    strip.text = element_text(face = "bold", size = 9),
    strip.background = element_blank(),
    plot.margin = margin(5, 7, 5, 7)
  )

save_base_panel <- function(path, width, height, expr) {
  png(path, width = width, height = height, res = 300, bg = "white")
  on.exit(dev.off(), add = TRUE)
  force(expr)
}

# A. Soft power diagnostics with sparse labels to avoid overlap.
soft_label_powers <- unique(c(1, 3, 5, selected_power, 10, 20, 30))
make_soft_plot <- function(metric_col, y_label, x_label = FALSE, scale_fit = FALSE) {
  df <- power_table %>%
    transmute(
      Power,
      value = .data[[metric_col]],
      label = ifelse(Power %in% soft_label_powers, as.character(Power), "")
    )
  p <- ggplot(df, aes(Power, value))
  if (scale_fit) {
    p <- p +
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0.8, fill = "#D8D8D8", alpha = 0.78) +
      geom_hline(yintercept = 0.8, linetype = 2, linewidth = 0.35)
  }
  p +
    geom_line(color = "#555555", linewidth = 0.35) +
    geom_point(size = 1.45, color = "black") +
    geom_point(data = subset(df, Power == selected_power), size = 2.8, color = "black") +
    ggrepel::geom_text_repel(
      data = subset(df, label != ""),
      aes(label = label),
      size = 2.15,
      min.segment.length = Inf,
      box.padding = 0.10,
      point.padding = 0.07,
      max.overlaps = Inf,
      seed = 20260509
    ) +
    geom_vline(xintercept = selected_power, linetype = 2, linewidth = 0.35) +
    scale_x_continuous(breaks = c(0, 10, 20, 30), limits = c(0, 31), expand = expansion(mult = c(0.02, 0.03))) +
    base_theme +
    theme(
      panel.grid.major = element_line(color = "#E7E7E7", linewidth = 0.32),
      plot.margin = margin(4, 5, 4, 5)
    ) +
    labs(x = if (x_label) "Soft Power Threshold" else NULL, y = y_label)
}

soft_panel <- (
  make_soft_plot("SFT.R.sq", "Scale-free Topology Model Fit", scale_fit = TRUE) +
    make_soft_plot("mean.k.", "Mean Connectivity")
) / (
  make_soft_plot("median.k.", "Median Connectivity", x_label = TRUE) +
    make_soft_plot("max.k.", "Max Connectivity", x_label = TRUE)
)
ggsave(file.path(tmp_dir, "A_soft_power.png"), soft_panel, width = 5.5, height = 4.6, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block12_panel_A_soft_power_diagnostics.png"), soft_panel, width = 5.5, height = 4.6, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block12_panel_A_soft_power_diagnostics.pdf"), soft_panel, width = 5.5, height = 4.6, bg = "white")

# B. hdWGCNA dendrogram.
save_base_panel(file.path(tmp_dir, "B_dendrogram.png"), 1800, 1500, {
  par(mar = c(2.8, 4.3, 3, 1.2), cex = 0.7)
  PlotDendrogram(
    obj,
    groupLabels = "Module colors",
    dendroLabels = FALSE,
    main = "hdWGCNA Dendrogram",
    wgcna_name = wgcna_name
  )
})
pdf(file.path(fig_dir, "Block12_panel_B_hdWGCNA_dendrogram.pdf"), width = 6, height = 5, bg = "white")
par(mar = c(2.8, 4.3, 3, 1.2), cex = 0.7)
PlotDendrogram(
  obj,
  groupLabels = "Module colors",
  dendroLabels = FALSE,
  main = "hdWGCNA Dendrogram",
  wgcna_name = wgcna_name
)
dev.off()
file.copy(file.path(tmp_dir, "B_dendrogram.png"), file.path(fig_dir, "Block12_panel_B_hdWGCNA_dendrogram.png"), overwrite = TRUE)

# C. Top kME hub genes, horizontal and readable.
kme_rows <- lapply(display_modules, function(mod) {
  k_col <- paste0("kME_", mod)
  modules %>%
    filter(module == mod) %>%
    transmute(module = mod, gene_name, kME = .data[[k_col]]) %>%
    arrange(desc(kME)) %>%
    slice_head(n = 8) %>%
    mutate(gene_label = factor(gene_name, levels = rev(gene_name)))
}) %>%
  bind_rows()
kme_rows$module <- factor(kme_rows$module, levels = display_modules)
kme_panel <- ggplot(kme_rows, aes(kME, gene_label, fill = module)) +
  geom_col(width = 0.74) +
  facet_wrap(~ module, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = setNames(module_color(display_modules), display_modules)) +
  scale_x_continuous(limits = c(0, 0.95), breaks = c(0, 0.4, 0.8)) +
  base_theme +
  theme(
    legend.position = "none",
    panel.spacing.x = unit(0.8, "lines"),
    axis.title.y = element_blank(),
    axis.text.y = element_text(face = "italic", size = 6.6),
    strip.text = element_text(size = 8.6)
  ) +
  labs(x = "kME")
ggsave(file.path(tmp_dir, "C_kme.png"), kme_panel, width = 7.2, height = 3.35, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block12_panel_C_top_kME_hub_genes.png"), kme_panel, width = 7.2, height = 3.35, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block12_panel_C_top_kME_hub_genes.pdf"), kme_panel, width = 7.2, height = 3.35, bg = "white")

# D. Module scores on fibroblast UMAP; crop rare outliers so the cell cloud is visible.
umap <- as.data.frame(Embeddings(obj, "umap")) %>%
  tibble::rownames_to_column("Cell")
colnames(umap)[2:3] <- c("UMAP_1", "UMAP_2")
xlim <- as.numeric(quantile(umap$UMAP_1, probs = c(0.005, 0.995), na.rm = TRUE))
ylim <- as.numeric(quantile(umap$UMAP_2, probs = c(0.005, 0.995), na.rm = TRUE))
score_long <- as.data.frame(module_scores[, display_modules, drop = FALSE]) %>%
  tibble::rownames_to_column("Cell") %>%
  pivot_longer(all_of(display_modules), names_to = "module", values_to = "score") %>%
  left_join(umap, by = "Cell") %>%
  group_by(module) %>%
  mutate(score_scaled = as.numeric(scale(as.numeric(score)))) %>%
  ungroup()
umap_plots <- lapply(display_modules, function(mod) {
  df <- score_long %>% filter(module == mod) %>% arrange(score_scaled)
  ggplot() +
    geom_point(data = umap, aes(UMAP_1, UMAP_2), color = "#D9D9D9", size = 0.25, alpha = 0.5) +
    geom_point(data = df, aes(UMAP_1, UMAP_2, color = score_scaled), size = 0.28, alpha = 0.85) +
    scale_color_gradient(low = "#F2F2F2", high = module_color(mod), limits = c(-1, 2), oob = scales::squish) +
    coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE) +
    theme_void(base_size = 8) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 8.3),
      legend.position = "right",
      legend.key.height = unit(0.22, "in"),
      legend.key.width = unit(0.055, "in"),
      legend.title = element_blank(),
      legend.text = element_blank(),
      plot.margin = margin(5, 3, 2, 2)
    ) +
    labs(title = mod)
})
feature_panel <- wrap_plots(umap_plots, ncol = 3)
ggsave(file.path(tmp_dir, "D_umap.png"), feature_panel, width = 5.9, height = 3.75, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block12_panel_D_module_score_umap.png"), feature_panel, width = 5.9, height = 3.75, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block12_panel_D_module_score_umap.pdf"), feature_panel, width = 5.9, height = 3.75, bg = "white")

# E. Module score correlogram for displayed modules.
score_cor_mat <- as.data.frame(module_scores[, display_modules, drop = FALSE])
score_cor_mat[] <- lapply(score_cor_mat, as.numeric)
cor_mat <- cor(score_cor_mat, use = "pairwise.complete.obs")
n_mod <- length(display_modules)
cor_df <- expand.grid(row_i = seq_len(n_mod), col_i = seq_len(n_mod))
cor_df$module_y <- display_modules[cor_df$row_i]
cor_df$module_x <- display_modules[cor_df$col_i]
cor_df$correlation <- mapply(function(x, y) cor_mat[x, y], cor_df$module_x, cor_df$module_y)
cor_df$diag <- cor_df$row_i == cor_df$col_i
cor_df$upper <- cor_df$col_i > cor_df$row_i

cor_panel <- ggplot(cor_df, aes(col_i, n_mod - row_i + 1)) +
  geom_tile(fill = "white", color = "#D0D0D0", linewidth = 0.35) +
  geom_point(
    data = subset(cor_df, upper),
    aes(size = abs(correlation), fill = correlation),
    shape = 21,
    color = "#B4B4B4",
    stroke = 0.25,
    alpha = 0.95
  ) +
  geom_segment(
    data = subset(cor_df, diag),
    aes(x = col_i - 0.34, xend = col_i + 0.34, y = n_mod - row_i + 1 - 0.34, yend = n_mod - row_i + 1 + 0.34),
    inherit.aes = FALSE,
    color = "#C040FF",
    linewidth = 0.55
  ) +
  scale_x_continuous(breaks = seq_len(n_mod), labels = display_modules, position = "top") +
  scale_y_continuous(breaks = rev(seq_len(n_mod)), labels = display_modules) +
  scale_fill_gradient2(low = "#178A4A", mid = "white", high = "#B044FF", midpoint = 0, limits = c(-1, 1)) +
  scale_size_continuous(range = c(4, 13), guide = "none") +
  coord_fixed(clip = "off") +
  base_theme +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 0, vjust = 0.5, size = 8.2),
    axis.text.y = element_text(size = 8.2),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "right",
    panel.border = element_blank()
  ) +
  labs(fill = NULL)
ggsave(file.path(tmp_dir, "E_correlogram.png"), cor_panel, width = 4.8, height = 4.25, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block12_panel_E_module_score_correlogram.png"), cor_panel, width = 4.8, height = 4.25, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block12_panel_E_module_score_correlogram.pdf"), cor_panel, width = 4.8, height = 4.25, bg = "white")

# F. Module score dotplot across HMS/MMS/LMS states.
state_order <- c("HMS", "MMS", "LMS")
dot_df <- as.data.frame(module_scores[, display_modules, drop = FALSE]) %>%
  tibble::rownames_to_column("Cell") %>%
  left_join(
    obj@meta.data %>%
      tibble::rownames_to_column("Cell") %>%
      select(Cell, MechanicalState),
    by = "Cell"
  ) %>%
  mutate(MechanicalState = factor(as.character(MechanicalState), levels = state_order)) %>%
  pivot_longer(all_of(display_modules), names_to = "module", values_to = "score") %>%
  group_by(module, MechanicalState) %>%
  summarise(
    average_expression = mean(score, na.rm = TRUE),
    percent_expressed = mean(score > 0, na.rm = TRUE) * 100,
    .groups = "drop"
  ) %>%
  group_by(module) %>%
  mutate(z_expression = as.numeric(scale(average_expression))) %>%
  ungroup() %>%
  mutate(
    module = factor(module, levels = rev(display_modules)),
    MechanicalState = factor(as.character(MechanicalState), levels = state_order)
  )

hms_y <- which(levels(dot_df$module) %in% hms_modules)
dot_panel <- ggplot(dot_df, aes(MechanicalState, module)) +
  geom_point(aes(size = percent_expressed, color = z_expression)) +
  scale_color_gradient2(low = "#2A8C8C", mid = "#F7F7F3", high = "#BE1E2D", midpoint = 0, limits = c(-1.25, 1.25), oob = scales::squish) +
  scale_size_continuous(range = c(2.2, 8.8), breaks = c(25, 50, 75)) +
  base_theme +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.35),
    legend.position = "right"
  ) +
  labs(size = "Percent Expressed", color = "Average Expression")
if (length(hms_y) > 0) {
  dot_panel <- dot_panel +
    annotate(
      "rect",
      xmin = 0.55,
      xmax = 1.45,
      ymin = min(hms_y) - 0.48,
      ymax = max(hms_y) + 0.48,
      color = "red",
      linetype = "dotted",
      linewidth = 0.7,
      fill = NA
    )
}
ggsave(file.path(tmp_dir, "F_dotplot.png"), dot_panel, width = 4.8, height = 4.2, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block12_panel_F_module_state_dotplot.png"), dot_panel, width = 4.8, height = 4.2, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block12_panel_F_module_state_dotplot.pdf"), dot_panel, width = 4.8, height = 4.2, bg = "white")

label_panel <- function(img, label) {
  image_annotate(
    img,
    text = label,
    size = 46,
    gravity = "northwest",
    location = "+22+14",
    font = "Times",
    weight = 700,
    color = "black"
  )
}
read_part <- function(name) image_read(file.path(tmp_dir, name))

A <- label_panel(image_resize(read_part("A_soft_power.png"), "1600x1150!"), "A")
B <- label_panel(image_resize(read_part("B_dendrogram.png"), "1600x1150!"), "B")
C <- label_panel(image_resize(read_part("C_kme.png"), "1600x900!"), "C")
D <- label_panel(image_resize(read_part("D_umap.png"), "1600x900!"), "D")
E <- label_panel(image_resize(read_part("E_correlogram.png"), "1600x1100!"), "E")
F <- label_panel(image_resize(read_part("F_dotplot.png"), "1600x1100!"), "F")

final <- image_append(
  c(
    image_append(c(A, B)),
    image_append(c(C, D)),
    image_append(c(E, F))
  ),
  stack = TRUE
)

out_png <- file.path(fig_dir, "Block12_hdWGCNA_reference_style_live_like.png")
out_pdf <- file.path(fig_dir, "Block12_hdWGCNA_reference_style_live_like.pdf")
master_png <- file.path(fig_dir, "Block12_hdWGCNA_master_figure_live_style.png")
master_pdf <- file.path(fig_dir, "Block12_hdWGCNA_master_figure_live_style.pdf")
image_write(final, path = out_png, format = "png")
image_write(final, path = out_pdf, format = "pdf")
file.copy(out_png, master_png, overwrite = TRUE)
file.copy(out_pdf, master_pdf, overwrite = TRUE)

writeLines(
  c(
    "master_figure\tfigures/Block12_hdWGCNA_master_figure_live_style.png",
    paste0("display_modules\t", paste(display_modules, collapse = ",")),
    paste0("hms_related_modules\t", paste(hms_modules, collapse = ",")),
    paste0("selected_power\t", selected_power),
    "individual_panels\tBlock12_panel_A_soft_power_diagnostics.png; Block12_panel_B_hdWGCNA_dendrogram.png; Block12_panel_C_top_kME_hub_genes.png; Block12_panel_D_module_score_umap.png; Block12_panel_E_module_score_correlogram.png; Block12_panel_F_module_state_dotplot.png",
    "panel_D\tModule scores projected on cropped fibroblast UMAP coordinates"
  ),
  file.path(out_dir, "reference_style_figure_summary.txt")
)
