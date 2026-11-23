suppressPackageStartupMessages({
  library(ggplot2)
  library(svglite)
  library(ragg)
})

NC <- list(
  LMS = "#4E86B5",
  MMS = "#969696",
  HMS = "#C94F53",
  low = "#2F8F93",
  high = "#D15455",
  strip = "#9BCB8F",
  # a neutral strip: the former pale green (#DDEFD8) was decorative and read as
  # a third hue beside the figure's red (mechanical) and blue (trait relevance)
  strip_light = "#EFEFEF",
  ink = "#242424",
  pale = "#E8E8E8",
  accent = "#C62828"
)

theme_nc <- function(base_size = 7, base_family = "Helvetica") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = NC$ink),
      axis.ticks = element_line(linewidth = 0.35, colour = NC$ink),
      axis.text = element_text(size = base_size - 0.4, colour = NC$ink),
      axis.title = element_text(size = base_size, colour = NC$ink),
      legend.title = element_text(size = base_size - 0.2),
      legend.text = element_text(size = base_size - 0.5),
      legend.key.height = unit(3.2, "mm"),
      legend.key.width = unit(3.2, "mm"),
      strip.background = element_rect(fill = NC$strip_light, colour = NA),
      strip.text = element_text(size = base_size, face = "bold", colour = NC$ink,
                                margin = margin(1.5, 2, 1.5, 2)),
      plot.title = element_text(size = base_size + 0.8, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = base_size - 0.2, colour = "#555555"),
      plot.tag = element_text(size = 9, face = "bold"),
      panel.grid = element_blank(),
      plot.margin = margin(3, 3, 3, 3)
    )
}

strip_title <- function(ax, text, color = NC$strip) {
  ax + labs(title = text) +
    theme(
      plot.title = element_text(
        size = 7, face = "bold", hjust = 0.5,
        margin = margin(2, 2, 2, 2), colour = NC$ink
      ),
      plot.background = element_rect(fill = "white", colour = NA)
    )
}

# A figure panel carries no explanatory text of its own. Every symbol, scale and
# test belongs in the figure legend, which is where a journal defines them, and the
# notes that explain why a panel is drawn the way it is belong in this code. Several
# panels had grown captions that did both, including some that narrated what an
# earlier version of the panel had looked like. The caption text stays in the scripts
# as the record of each decision; this strips it on the way out, for every panel at
# once, so no panel can ship with it again.
drop_caption <- function(p) {
  if (inherits(p, "patchwork")) {
    if (!is.null(p$patches$annotation)) p$patches$annotation$caption <- NULL
    p <- p & ggplot2::theme(plot.caption = ggplot2::element_blank())
  } else if (inherits(p, "ggplot")) {
    p$labels$caption <- NULL
    p <- p + ggplot2::theme(plot.caption = ggplot2::element_blank())
  }
  p
}

save_pub_r <- function(plot, filename, width_mm = 183, height_mm = 120,
                       dpi = 600, bg = "white") {
  plot <- drop_caption(plot)
  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  w <- width_mm / 25.4
  h <- height_mm / 25.4

  svglite::svglite(paste0(filename, ".svg"), width = w, height = h,
                   bg = bg)
  print(plot)
  invisible(dev.off())

  grDevices::pdf(paste0(filename, ".pdf"), width = w, height = h,
                 family = "Helvetica", bg = bg, useDingbats = FALSE)
  print(plot)
  invisible(dev.off())

  ragg::agg_png(paste0(filename, ".png"), width = w, height = h,
                units = "in", res = dpi, background = bg,
                scaling = 1)
  print(plot)
  invisible(dev.off())
}

format_p <- function(p) {
  if (is.na(p)) return("P = NA")
  if (p < 1e-3) {
    superscript <- function(x) {
      chars <- strsplit(as.character(x), "", fixed = TRUE)[[1]]
      map <- c(`-` = "⁻", `0` = "⁰", `1` = "¹", `2` = "²", `3` = "³",
               `4` = "⁴", `5` = "⁵", `6` = "⁶", `7` = "⁷", `8` = "⁸", `9` = "⁹")
      paste0(unname(map[chars]), collapse = "")
    }
    exponent <- floor(log10(p))
    mantissa <- p / (10^exponent)
    return(paste0("P = ", formatC(mantissa, format = "f", digits = 1),
                  "×10", superscript(exponent)))
  }
  paste0("P = ", formatC(p, format = "f", digits = 4))
}

p_plotmath <- function(p) {
  if (is.na(p)) return("italic(P) == NA")
  if (p < 1e-3) {
    exponent <- floor(log10(p))
    mantissa <- p / (10^exponent)
    # 9.96e-24 rounds to a mantissa of 10.0 and was printed as "10 x 10^-24";
    # carry the rounding into the exponent instead.
    if (round(mantissa, 1) >= 10) {
      mantissa <- mantissa / 10
      exponent <- exponent + 1
    }
    return(sprintf("italic(P) == %.1f %%*%% 10^%d", mantissa, exponent))
  }
  sprintf("italic(P) == %.4f", p)
}
