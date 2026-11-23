## Figure 3: HMS fibroblast communication and the laminin-integrin/ECM axis.
## Self-contained (theme + palette + helpers inline). Run: Rscript Figure3_source.R
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(dplyr); library(scales)
  library(data.table); library(png); library(grid); library(CellChat); library(ragg)
})
ROOT <- Sys.getenv("LIHC_ROOT", ".")
gp <- function(p) Sys.glob(file.path(ROOT, p))[1]
PKG <- file.path(ROOT, "figures")
OUT <- Sys.getenv("NC_FINAL_OUT", unset = file.path(PKG, "main_figures"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
PANEL_OUT <- file.path(OUT, "editable_svg_panels", "Figure3")
dir.create(PANEL_OUT, showWarnings = FALSE, recursive = TRUE)

MECH <- "#C44E52"
SC <- c(LMS = "#4A7CA8", MMS = "#B7B7B7", HMS = "#C44E52")
MECH_GRAD <- c("#F3ECEA", "#E9C4B4", "#E07B5A", "#C44E52", "#7B2233")
LV <- c("LMS", "MMS", "HMS")
theme_nc <- function(base = 7) theme_classic(base_size = base, base_family = "Arial") +
  theme(axis.line = element_line(linewidth = .35, colour = "black"),
        axis.ticks = element_line(linewidth = .35, colour = "black"),
        axis.text = element_text(colour = "black", size = base - 1),
        plot.title = element_text(size = base + 0.5, face = "bold", hjust = 0),
        legend.title = element_text(size = base - 1.2), legend.text = element_text(size = base - 1.6),
        legend.key.size = unit(3, "mm"), legend.background = element_blank(),
        plot.margin = margin(3, 4, 3, 3), panel.grid = element_blank())
theme_set(theme_nc())

svg_to_pdf <- function(svg_path, pdf_path) {
  soffice <- Sys.which("soffice")
  if (!nzchar(soffice) || !file.exists(svg_path)) {
    message("PDF skipped for ", basename(svg_path), ": LibreOffice or SVG unavailable")
    return(invisible(FALSE))
  }
  pdf_tmp <- tempfile("figure3_pdf_")
  dir.create(pdf_tmp)
  status <- system2(soffice, c("--headless", "--convert-to", "pdf", "--outdir", pdf_tmp,
                              svg_path), stdout = FALSE, stderr = FALSE)
  converted <- file.path(pdf_tmp, sub("\\.svg$", ".pdf", basename(svg_path)))
  if (status == 0 && file.exists(converted)) {
    file.copy(converted, pdf_path, overwrite = TRUE)
  } else {
    message("PDF conversion failed for ", basename(svg_path))
  }
  unlink(pdf_tmp, recursive = TRUE)
}

## ---- data ----
og   <- fread(gp("results/block06_*/data/block06_fibroblast_state_outgoing_pathways.tsv"))
lr   <- fread(gp("results/block06_*/data/block06_fibroblast_state_interactions.tsv"))
wt   <- fread(gp("results/block06_*/data/block06_cellchat_net_weight_matrix_long.tsv"))

state_lab <- function(s) sub("^Fibroblast_", "", s)

## a — original CellChat communication circle.
cellchat <- readRDS(gp("results/block06_*/data/block06_cellchat_object.rds"))
net <- cellchat@net$weight
group_size <- as.numeric(table(cellchat@idents))
group_cols <- c(
  B = "#C05AA3", Endothelial = "#2E62A6", Fibroblast_HMS = "#C83349",
  Fibroblast_LMS = "#20A56A", Fibroblast_MMS = "#E7682A",
  Hepatocyte = "#7B3FA1", Myeloid = "#F4A300", T_NK = "#2AAAC7"
)
group_cols <- group_cols[rownames(net)]
circle_png <- tempfile(fileext = ".png")
ragg::agg_png(circle_png, width = 2200, height = 1650, units = "px", res = 300,
              background = "white")
par(mar = c(.25, .25, .25, .25), xpd = NA)
CellChat::netVisual_circle(net, color.use = group_cols, vertex.weight = group_size,
                          weight.scale = TRUE, vertex.label.cex = .8,
                          vertex.label.color = "black", title.name = NULL, margin = .12)
dev.off()
circle_img <- png::readPNG(circle_png)
p_a <- ggplot() +
  annotation_custom(rasterGrob(circle_img, interpolate = TRUE), -Inf, Inf, -Inf, Inf) +
  coord_fixed(ratio = nrow(circle_img) / ncol(circle_img), expand = FALSE) +
  labs(title = "Communication strength") +
  theme_void(base_family = "Arial") +
  theme(plot.title = element_text(size = 7.5, face = "bold", hjust = 0),
        plot.margin = margin(3, 3, 3, 3))

## b — HMS/MMS/LMS outgoing-pathway heatmap, top pathways by total probability
og[, state := factor(state_lab(source), LV)]
top_paths <- og[, .(tot = sum(outgoing_prob)), by = pathway_name][order(-tot)][1:12, pathway_name]
ogb <- og[pathway_name %in% top_paths]
ogb[, pathway_name := factor(pathway_name, top_paths)]
hl_path <- c("LAMININ", "COLLAGEN", "FN1")
p_b <- ggplot(ogb, aes(pathway_name, state, fill = outgoing_prob)) +
  geom_tile(colour = "white", linewidth = .5) +
  scale_fill_gradientn(colours = MECH_GRAD, name = "Outgoing communication\nprobability") +
  labs(x = NULL, y = NULL, title = "Outgoing pathways by state") + theme_nc() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 5.6,
                                    colour = ifelse(top_paths %in% hl_path, MECH, "black"),
                                    face = ifelse(top_paths %in% hl_path, "bold", "plain")))

## c — LAMININ ligand-receptor pairs sent BY each fibroblast state (LAMB1/LAMB2/
##     LAMA/LAMC -> ITGA*_ITGB1 / CD44 / DAG1): laminin-associated receptor axes.
lam <- lr[pathway_name == "LAMININ" & source %like% "^Fibroblast_"]
lam[, state := factor(state_lab(source), LV)]
lam[, pair := paste0(ligand, "->", receptor)]
lam_sum <- lam[, .(prob = sum(prob), nsig = sum(pval < 0.05)), by = .(state, pair, ligand)]
top_pairs <- lam_sum[, .(tot = sum(prob)), by = pair][order(-tot)][1:10, pair]
lam_sum <- lam_sum[pair %in% top_pairs]
lam_sum[, pair := factor(pair, rev(top_pairs))]
lam_sum[, is_lamb1 := grepl("^LAMB1", pair)]
p_c <- ggplot(lam_sum, aes(state, pair, size = prob, colour = state)) +
  geom_point() +
  scale_colour_manual(values = SC, name = "State") +
  scale_size_area(max_size = 4.2, name = "Interaction\nprobability") +
  labs(x = NULL, y = NULL, title = "State-associated laminin interactions") + theme_nc() +
  theme(axis.text.y = element_text(face = ifelse(rev(top_pairs) %in% top_pairs[grepl("^LAMB1", top_pairs)], "bold", "plain"),
                                    colour = ifelse(rev(top_pairs) %in% top_pairs[grepl("^LAMB1", top_pairs)], MECH, "black")),
        legend.position = "right")

## d — Fibroblast_HMS outgoing signaling is ECM-dominated (top-ranked pathways as sender)
hms_out <- og[source == "Fibroblast_HMS"][order(-outgoing_prob)][1:12]
hms_out[, pathway_name := factor(pathway_name, rev(pathway_name))]
hms_out[, ecm := pathway_name %in% c("LAMININ", "COLLAGEN", "FN1", "THBS", "SPP1")]
p_d <- ggplot(hms_out, aes(outgoing_prob, pathway_name, fill = ecm)) +
  geom_col(width = .66) +
  scale_fill_manual(values = c(`TRUE` = MECH, `FALSE` = "#BDBDBD"),
                    breaks = c(TRUE, FALSE), labels = c("ECM-associated", "Other"), name = NULL) +
  labs(x = "Outgoing probability", y = NULL, title = "HMS top outgoing pathways") + theme_nc() +
  theme(legend.position = "bottom", legend.key.size = unit(2.2, "mm"))

## e — total outgoing communication strength per fibroblast state (sender-side)
sender <- wt[source %like% "^Fibroblast_"][, .(strength = sum(weight)), by = source]
sender[, state := factor(state_lab(source), LV)]
p_e <- ggplot(sender, aes(state, strength, fill = state)) +
  geom_col(width = .6) +
  scale_fill_manual(values = SC, guide = "none") +
  labs(x = NULL, y = "Total outgoing strength", title = "Sender strength") + theme_nc()

fig <- (p_a | p_b) /
       (p_c | p_d) +
  plot_layout(heights = c(1.05, 1), widths = c(1.05, 1)) +
  plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(size = 9, face = "bold", family = "Arial"))

w <- 183 / 25.4; h <- 125 / 25.4
ggsave(file.path(OUT, "Figure3.png"), fig, width = w, height = h, dpi = 400)
tryCatch({ svglite::svglite(file.path(OUT, "Figure3.svg"), width = w, height = h); print(fig); dev.off() },
         error = function(e) message("svg skipped: ", conditionMessage(e)))
svg_to_pdf(file.path(OUT, "Figure3.svg"), file.path(OUT, "Figure3.pdf"))

## The aggregate sender-strength boundary result is retained in Supplementary
## Figure S4 rather than used as a main-story panel.
MOVED <- file.path(PKG, "supplementary_figures", "panels_moved_from_main")
dir.create(MOVED, showWarnings = FALSE, recursive = TRUE)
tryCatch(
  ggsave(file.path(MOVED, "Fig3_sender_strength.png"), p_e, width = 3.0, height = 3.4, dpi = 600),
  error = function(e) message("moved PNG skipped: ", conditionMessage(e))
)
tryCatch(
  ggsave(file.path(MOVED, "Fig3_sender_strength.svg"), p_e, width = 3.0, height = 3.4, device = svglite::svglite),
  error = function(e) message("moved SVG skipped: ", conditionMessage(e))
)
pdf_tmp <- tempfile("fig3_sender_pdf_")
dir.create(pdf_tmp)
soffice <- Sys.which("soffice")
if (nzchar(soffice)) {
  system2(soffice, c("--headless", "--convert-to", "pdf", "--outdir", pdf_tmp,
                     file.path(MOVED, "Fig3_sender_strength.svg")),
          stdout = FALSE, stderr = FALSE)
  converted <- file.path(pdf_tmp, "Fig3_sender_strength.pdf")
  if (file.exists(converted)) file.copy(converted, file.path(MOVED, "Fig3_sender_strength.pdf"), overwrite = TRUE)
}

## Standalone editable panels use the same plot objects as the composite so
## colours, labels and emphasis cannot drift between the two export sets.
panel_dims <- list(a = c(4.4, 3.8), b = c(4.4, 3.5), c = c(4.6, 3.6), d = c(3.4, 3.4))
panel_plots <- list(a = p_a, b = p_b, c = p_c, d = p_d)
for (nm in names(panel_plots)) {
  dims <- panel_dims[[nm]]
  tryCatch(
    ggsave(file.path(PANEL_OUT, paste0(nm, ".svg")), panel_plots[[nm]],
           width = dims[1], height = dims[2], device = svglite::svglite),
    error = function(e) message("standalone SVG skipped for ", nm, ": ", conditionMessage(e))
  )
  tryCatch(
    ggsave(file.path(PANEL_OUT, paste0(nm, ".png")), panel_plots[[nm]],
           width = dims[1], height = dims[2], dpi = 600),
    error = function(e) message("standalone PNG skipped for ", nm, ": ", conditionMessage(e))
  )
  svg_to_pdf(file.path(PANEL_OUT, paste0(nm, ".svg")),
             file.path(PANEL_OUT, paste0(nm, ".pdf")))
}

cat("wrote final reproducible output/Figure3.{png,svg,pdf} | LAMININ LR rows:", nrow(lam), "\n")
