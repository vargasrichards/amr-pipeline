# style.R - shared theme, colours, figure export and the "skip" convention.
#
# House style: no title/subtitle/caption/footnote text inside figures; uppercase bold panel tags
# (A, B, ...); black text (grey only for de-emphasised data marks); short legend/axis/panel titles.
#
# Skip convention: every figure function returns a ggplot/patchwork, or NULL after a message()
# "skip <figure>: <reason>" when its inputs are absent or too small (see skip_figure()).

#' Colours of the data sources compared across figures (tools and laboratory phenotype)
SOURCE_COLOURS <- c(RGI = "#1f6f8b", AMRFinderPlus = "#c07a1e", `CDC PBP (meningitis)` = "#7a1f5c",
                    `CDC PBP (non-meningitis)` = "#c45a9e", `Lab resistant` = "grey20")

#' Tool display order
TOOLS <- c("RGI", "AMRFinderPlus")

#' Genotype sources compared with laboratory phenotypes (tools + CDC PBP predictor contexts)
GENO_SOURCES <- c(TOOLS, "CDC PBP (meningitis)", "CDC PBP (non-meningitis)")

#' Colours of mobile-element classes and AMR-gene locations
MGE_COLOURS <- c(chromosome = "grey60", plasmid = "#1f6f8b", provirus = "#c07a1e", virus = "#6a4c93")

#' Colours of quality tiers
TIER_COLOURS <- c(high = "#08519c", medium_high = "#6baed6", low = "#fdae6b", unassessed = "grey70",
                  excluded = "#a50f15")

#' Base ggplot2 theme for line, bar and point figures (black text)
#' @param base_size base font size (pt)
#' @return ggplot2 theme
theme_amr <- function(base_size = 8) {
  ggplot2::theme_classic(base_size = base_size) + ggplot2::theme(
    text = ggplot2::element_text(colour = "black"),
    axis.text = ggplot2::element_text(size = base_size - 1.5, colour = "black"),
    axis.title = ggplot2::element_text(size = base_size, colour = "black"),
    axis.line = ggplot2::element_line(linewidth = 0.3), axis.ticks = ggplot2::element_line(linewidth = 0.3),
    legend.title = ggplot2::element_text(size = base_size - 1), legend.text = ggplot2::element_text(size = base_size - 1.5),
    legend.key.size = grid::unit(8, "pt"),
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(size = base_size - 1, hjust = 0, colour = "black"),
    strip.text.y = ggplot2::element_text(angle = 0, hjust = 0, colour = "black"),
    panel.spacing = grid::unit(4, "pt"),
    plot.title = ggplot2::element_text(size = base_size, hjust = 0),
    plot.tag = ggplot2::element_text(size = base_size + 2, face = "bold", colour = "black"))
}

#' Tag the panels of a patchwork A, B, C ... (uppercase, bold via theme_amr)
#' @param p patchwork object
#' @return patchwork with tags
tag_panels <- function(p) p + patchwork::plot_annotation(tag_levels = "A")

#' Combine a list of panels (NULL entries dropped) into a tagged patchwork
#' @param panels list of ggplot objects or NULL
#' @param ... passed to patchwork::wrap_plots (ncol, widths, ...)
#' @return patchwork, a single ggplot (tagged "A"), or NULL when every panel is NULL
combine_panels <- function(panels, ...) {
  panels <- Filter(Negate(is.null), panels)
  if (!length(panels)) return(NULL)
  tag_panels(patchwork::wrap_plots(panels, ...))
}

#' Report that a figure is skipped and return NULL
#' @param figure figure name; @param reason short reason
#' @return NULL (invisibly)
skip_figure <- function(figure, reason) {
  message(sprintf("skip %s: %s", figure, reason))
  invisible(NULL)
}

#' TRUE when a table exists and has at least `min_rows` rows
#' @param df data frame or NULL
#' @param min_rows minimum number of rows
has_rows <- function(df, min_rows = 1) !is.null(df) && is.data.frame(df) && nrow(df) >= min_rows

#' Save a figure as a 300-dpi PNG and a cairo PDF (so Unicode such as "\u2265" renders)
#' @param p ggplot / patchwork
#' @param out_dir directory (created if needed)
#' @param name file stem
#' @param width,height size in inches
#' @return invisible character vector of written paths
save_figure <- function(p, out_dir, name, width, height) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  f <- file.path(out_dir, paste0(name, c(".png", ".pdf")))
  ggplot2::ggsave(f[1], p, width = width, height = height, dpi = 300, bg = "white", limitsize = FALSE)
  ggplot2::ggsave(f[2], p, width = width, height = height, bg = "white", device = grDevices::cairo_pdf,
                  limitsize = FALSE)
  invisible(f)
}

#' Shorten long labels (e.g. CARD model names) to at most `n` characters
#' @param x character vector; @param n maximum length
shorten <- function(x, n = 32) ifelse(nchar(x) > n, paste0(substr(x, 1, n - 1), "\u2026"), x)

#' Axis breaks restricted to whole numbers (count axes)
#' @param limits axis limits
int_breaks <- function(limits) { b <- pretty(limits); b[abs(b - round(b)) < 1e-9] }
