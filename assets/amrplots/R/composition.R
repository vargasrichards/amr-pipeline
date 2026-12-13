# composition.R - population composition through time at one location: the share of isolates belonging to each
# lineage (PopPUNK/GPSC), sequence type or serotype, per collection-year bin, as a stacked area on [0, 1].
#
# Colours come from PNWColors (Lauren Schiebelhut's Pacific Northwest palettes); the palette is interpolated to
# the number of groups shown, and "Other" (groups outside the top n) is grey.

#' Groups available for the composition figure: column of the metadata or lineage table, and axis label
COMPOSITION_GROUPS <- c(lineage = "Lineage", mlst = "Sequence type", serotype = "Serotype")

#' Per-isolate group, collection year and country
#'
#' `group`: "lineage" uses the PopPUNK lineage (sample_lineages.tsv), "mlst" and "serotype" the metadata columns.
#' Isolates without a group, a year or a country are dropped.
#' @param lin read_sample_lineages() output or NULL; @param meta read_metadata() output
#' @param group one of names(COMPOSITION_GROUPS)
#' @return tibble sample, group, year, country; NULL when the inputs are missing
composition_input <- function(lin, meta, group = "lineage") {
  if (!group %in% names(COMPOSITION_GROUPS)) stop("group must be one of ", paste(names(COMPOSITION_GROUPS), collapse = ", "))
  if (!has_rows(meta) || !all(c("sample", "year", "country") %in% names(meta))) return(NULL)
  g <- if (group == "lineage") {
    if (!has_rows(lin)) return(NULL)
    dplyr::transmute(lin, sample, group = lineage)
  } else {
    if (!group %in% names(meta)) return(NULL)
    dplyr::transmute(meta, sample, group = .data[[group]])
  }
  g %>% dplyr::filter(!is.na(group), group != "") %>%
    dplyr::inner_join(dplyr::select(meta, sample, year, country), by = "sample") %>%
    dplyr::filter(!is.na(year), !is.na(country), country != "") %>%
    dplyr::distinct(sample, .keep_all = TRUE)
}

#' Location with the most isolates that have a group and a year
#' @param ci composition_input() output
#' @return country name, or NA when empty
busiest_location <- function(ci) {
  if (!has_rows(ci)) return(NA_character_)
  dplyr::count(ci, country, sort = TRUE)$country[1]
}

#' Isolates of one location in year bins, with the groups outside the top n collapsed into "Other"
#'
#' The grouping the composition figures share: `composition_over_time()` counts these rows and
#' `resistance_over_time()` (dynamics.R) joins resistance calls to them, so a band of the stacked area and a
#' line of the resistance panel are the same isolates. Year bins are those of add_year_bins() (`width`,
#' `min_year`); bins with fewer than `min_n` isolates are dropped, so a fraction is never read off a handful
#' of genomes.
#' @param ci composition_input() output; @param location country ("" / NULL = busiest_location())
#' @param width year-bin width; @param min_year earliest year; @param min_n minimum isolates per bin
#' @param top_n groups kept; the rest become "Other"
#' @return tibble sample, location, bin, mid, bin_lab, group, total (isolates in the bin); NULL when empty
composition_assign <- function(ci, location = NULL, width = 5, min_year = 1990, min_n = 10, top_n = 10) {
  if (!has_rows(ci)) return(NULL)
  loc <- if (is.null(location) || !nzchar(location)) busiest_location(ci) else location
  x <- dplyr::filter(ci, country == loc)
  if (!has_rows(x)) return(NULL)
  x <- add_year_bins(x, width = width, min_year = min_year)
  if (!has_rows(x)) return(NULL)
  tot <- dplyr::count(x, bin, name = "total")
  tot <- dplyr::filter(tot, total >= min_n)
  if (!nrow(tot)) return(NULL)
  x <- dplyr::semi_join(x, tot, by = "bin")
  top <- dplyr::count(x, group, sort = TRUE)$group
  top <- utils::head(top, top_n)
  x %>% dplyr::mutate(group = ifelse(group %in% top, group, "Other")) %>%
    dplyr::left_join(tot, by = "bin") %>%
    dplyr::select(sample, location = country, bin, mid, bin_lab, group, total)
}

#' Composition of one location through time
#'
#' The `top_n` largest groups at the location are kept, the rest are collapsed into "Other"; within a bin the
#' fractions sum to 1. Arguments are those of composition_assign().
#' @param ci composition_input() output; @param location country ("" / NULL = busiest_location())
#' @param width year-bin width; @param min_year earliest year; @param min_n minimum isolates per bin
#' @param top_n groups kept; the rest become "Other"
#' @return tibble location, bin, mid, bin_lab, group, n, total, frac; NULL when nothing is left
composition_over_time <- function(ci, location = NULL, width = 5, min_year = 1990, min_n = 10, top_n = 10) {
  a <- composition_assign(ci, location, width, min_year, min_n, top_n)
  if (is.null(a)) return(NULL)
  a %>% dplyr::count(location, bin, mid, bin_lab, group, total, name = "n") %>%
    dplyr::mutate(frac = n / total) %>%
    dplyr::select(location, bin, mid, bin_lab, group, n, total, frac) %>%
    dplyr::arrange(bin, dplyr::desc(n))
}

#' Group order for the stacked area: largest overall first, "Other" last
#' @param comp composition_over_time() output
composition_levels <- function(comp) {
  o <- comp %>% dplyr::filter(group != "Other") %>% dplyr::count(group, wt = n, sort = TRUE) %>% dplyr::pull(group)
  c(o, if (any(comp$group == "Other")) "Other")
}

#' PNWColors fill scale for n groups ("Other" grey)
#' @param levels group levels (as returned by composition_levels())
#' @param palette PNWColors palette name (names(PNWColors::pnw_palettes))
#' @return named character vector of colours
composition_colours <- function(levels, palette = "Sunset2") {
  named <- setdiff(levels, "Other")
  cols <- if (length(named)) PNWColors::pnw_palette(palette, max(length(named), 3), type = "continuous")[seq_along(named)] else character()
  stats::setNames(c(cols, if ("Other" %in% levels) "grey75"), c(named, if ("Other" %in% levels) "Other"))
}

#' Figure: stacked area of the composition at one location through time (y on [0, 1])
#'
#' The area is drawn at the bin midpoints; bins without data leave a gap rather than interpolating across it.
#' A second axis is not used: bin sizes are in the table written next to the figure.
#' @param comp composition_over_time() output; @param group group name for the legend title (COMPOSITION_GROUPS)
#' @param palette PNWColors palette name
#' @param cols named colours to use (NULL = composition_colours(); lets the dynamics panels share one palette)
#' @return ggplot or NULL (skip)
plot_composition_area <- function(comp, group = "lineage", palette = "Sunset2", cols = NULL) {
  if (!has_rows(comp)) return(skip_figure("composition_area", "no location with enough isolates per year bin"))
  if (dplyr::n_distinct(comp$bin) < 2) return(skip_figure("composition_area", "fewer than 2 year bins"))
  lv <- composition_levels(comp)
  cols <- if (is.null(cols)) composition_colours(lv, palette) else
    c(cols[intersect(lv, names(cols))], composition_colours(setdiff(lv, names(cols)), palette))
  # every group gets a value in every bin (0 where absent), so the areas stack without gaps
  d <- tidyr::complete(comp, tidyr::nesting(bin, mid, bin_lab), group = lv, fill = list(n = 0, frac = 0)) %>%
    dplyr::mutate(group = factor(group, lv))
  ggplot2::ggplot(d, ggplot2::aes(mid, frac, fill = group)) +
    ggplot2::geom_area(colour = "white", linewidth = 0.15) +
    ggplot2::scale_fill_manual(values = cols, name = unname(COMPOSITION_GROUPS[group]), drop = FALSE) +
    ggplot2::scale_y_continuous(expand = c(0, 0), labels = scales::label_percent(accuracy = 1)) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::scale_x_continuous(breaks = sort(unique(comp$mid)), labels = comp$bin_lab[match(sort(unique(comp$mid)), comp$mid)],
                                expand = c(0, 0), guide = ggplot2::guide_axis(check.overlap = TRUE)) +
    ggplot2::labs(x = "Collection year", y = "Isolates") + theme_amr() +
    ggplot2::theme(legend.position = "right", legend.key.size = grid::unit(7, "pt"))
}
