# maps.R - world choropleths (Equal Earth projection, Natural Earth 1:50m countries).

MAP_CRS <- "+proj=eqearth +lon_0=0 +datum=WGS84"
MAP_GREY_LOW <- "grey78"   # sampled, but below the reporting threshold
MAP_GREY_NONE <- "grey94"  # no data

#' Country polygons (one per ISO3) and points for countries too small to see at world scale
#' @param small_km2 countries smaller than this also get a centroid dot
#' @return list(world = sf polygons with iso3, small = sf points with iso3)
world_geometry <- function(small_km2 = 40000) {
  sf::sf_use_s2(FALSE)
  w <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") %>%
    dplyr::filter(admin != "Antarctica") %>% dplyr::transmute(iso3 = adm0_a3) %>%
    dplyr::group_by(iso3) %>% dplyr::summarise(.groups = "drop") %>% sf::st_transform(MAP_CRS)
  small <- suppressWarnings(sf::st_point_on_surface(w[as.numeric(sf::st_area(w)) / 1e6 < small_km2, ]))
  list(world = w, small = small)
}

#' Map theme (void, black text, legend at the bottom)
#' @param base_size base font size (pt)
theme_map <- function(base_size = 8) {
  ggplot2::theme_void(base_size = base_size) + ggplot2::theme(
    text = ggplot2::element_text(colour = "black"),
    plot.title = ggplot2::element_text(size = base_size, hjust = 0, margin = ggplot2::margin(b = 1)),
    legend.title = ggplot2::element_text(size = base_size - 1), legend.text = ggplot2::element_text(size = base_size - 1.5),
    legend.key.height = grid::unit(5, "pt"), legend.key.width = grid::unit(32, "pt"), legend.position = "bottom",
    legend.box = "horizontal", legend.spacing.x = grid::unit(10, "pt"),
    plot.tag = ggplot2::element_text(size = base_size + 2, face = "bold"), plot.margin = ggplot2::margin(3, 3, 3, 3))
}

#' Continuous colour bar guide with the title on top
#' @param title legend title
colourbar <- function(title) ggplot2::guide_colourbar(title = title, title.position = "top", ticks.colour = "white", order = 1)

#' 0-100 % fill scale (rocket, darker = higher)
#' @param title legend title
pct_fill <- function(title) ggplot2::scale_fill_viridis_c(option = "rocket", direction = -1, limits = c(0, 100),
                                                         breaks = seq(0, 100, 25), guide = colourbar(title))

#' One choropleth panel
#'
#' @param df tibble with iso3 and value; value NA = country sampled but below threshold (drawn grey)
#' @param geo world_geometry() result
#' @param title short panel title
#' @param fill_scale ggplot2 continuous fill scale for `value`
#' @param low_lab legend label for below-threshold countries (NULL if none can occur)
#' @param none_lab legend label for countries absent from df
#' @param italic italicise the title (gene names)
#' @return ggplot
choropleth <- function(df, geo, title, fill_scale, low_lab = "Below threshold", none_lab = "No genomes", italic = FALSE) {
  st <- c(low_lab, none_lab)
  w <- geo$world %>% dplyr::left_join(df, by = "iso3") %>%
    dplyr::mutate(state = dplyr::case_when(!is.na(value) ~ "val", iso3 %in% df$iso3 ~ low_lab %||% none_lab, TRUE ~ none_lab))
  s <- geo$small %>% dplyr::inner_join(df, by = "iso3")
  ggplot2::ggplot() +
    ggplot2::geom_sf(data = dplyr::filter(w, state != "val") %>% dplyr::mutate(state = factor(state, st)),
                     ggplot2::aes(fill = state), colour = "white", linewidth = 0.07) +
    ggplot2::scale_fill_manual(values = stats::setNames(c(if (!is.null(low_lab)) MAP_GREY_LOW, MAP_GREY_NONE), st),
                               limits = st, drop = FALSE, name = NULL,
                               guide = ggplot2::guide_legend(order = 2, keywidth = grid::unit(8, "pt"), keyheight = grid::unit(6, "pt"),
                                                             ncol = 1, override.aes = list(colour = "grey60"))) +
    ggnewscale::new_scale_fill() +
    ggplot2::geom_sf(data = dplyr::filter(w, state == "val"), ggplot2::aes(fill = value), colour = "white", linewidth = 0.07) +
    ggplot2::geom_sf(data = dplyr::filter(s, is.na(value)), shape = 21, size = 1.4, stroke = 0.25, fill = MAP_GREY_LOW, colour = "grey35") +
    ggplot2::geom_sf(data = dplyr::filter(s, !is.na(value)), ggplot2::aes(fill = value), shape = 21, size = 1.4, stroke = 0.25, colour = "grey15") +
    fill_scale + ggplot2::coord_sf(crs = MAP_CRS, expand = FALSE, datum = NA) + ggplot2::labs(title = title) + theme_map() +
    ggplot2::theme(plot.title = ggplot2::element_text(face = if (italic) "italic" else "plain"))
}

#' Arrange map panels in a grid with one shared legend and A, B, ... tags
#' @param plots list of choropleth() panels; @param ncol columns
grid_maps <- function(plots, ncol = 2) {
  patchwork::wrap_plots(plots, ncol = ncol) + patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(tag_levels = "A") & ggplot2::theme(legend.position = "bottom")
}

#' Per-country % of genomes with each flag; NA when the country has fewer than min_n genomes
#' @param df tibble with iso3 and logical/0-1 columns `vars`
#' @param vars flag columns; @param min_n minimum genomes per country
#' @return tibble iso3, n, one % column per var
country_percent <- function(df, vars, min_n = 20) {
  df %>% dplyr::filter(!is.na(iso3)) %>% dplyr::group_by(iso3) %>%
    dplyr::summarise(n = dplyr::n(), dplyr::across(dplyr::all_of(vars), ~ 100 * mean(.x)), .groups = "drop") %>%
    dplyr::mutate(dplyr::across(dplyr::all_of(vars), ~ ifelse(n >= min_n, .x, NA)))
}

#' Grid of percentage choropleths, one per variable
#' @param pct country_percent() output; @param labels named vector var -> panel title
#' @param geo world_geometry(); @param legend_title legend title; @param min_n threshold used
#' @param italic italic panel titles
map_percent_grid <- function(pct, labels, geo, legend_title, min_n, italic = FALSE) {
  ps <- purrr::imap(labels, ~ choropleth(dplyr::transmute(pct, iso3, value = .data[[.y]]), geo, .x,
                                         pct_fill(legend_title), sprintf("< %d genomes", min_n), italic = italic))
  grid_maps(unname(ps))
}

#' Per-country sampling summary
#' @param meta read_metadata() output restricted to analysed genomes
#' @param multidrug tibble sample, multidrug (logical) or NULL
#' @param min_n minimum genomes for derived values (median year, % invasive, % multidrug)
#' @return tibble iso3, country, n, median_year, pct_invasive, pct_multidrug
country_summary <- function(meta, multidrug = NULL, min_n = 20) {
  m <- meta %>% dplyr::filter(!is.na(iso3))
  if (!is.null(multidrug)) m <- dplyr::left_join(m, multidrug, by = "sample") else m$multidrug <- NA
  m %>% dplyr::group_by(iso3) %>% dplyr::summarise(
    country = dplyr::first(country), n = dplyr::n(),
    median_year = ifelse(sum(!is.na(year)) >= min_n, stats::median(year, na.rm = TRUE), NA),
    pct_invasive = ifelse(sum(site %in% c("Invasive", "Carriage")) >= min_n,
                          100 * sum(site == "Invasive", na.rm = TRUE) / sum(site %in% c("Invasive", "Carriage")), NA),
    pct_multidrug = ifelse(sum(!is.na(multidrug)) >= min_n, 100 * mean(multidrug, na.rm = TRUE), NA),
    .groups = "drop")
}

#' Map figure: genomes per country, median collection year, % multidrug, % invasive (panels without data dropped)
#' @param cs country_summary() output; @param geo world_geometry(); @param min_n threshold used
#' @return patchwork or NULL (skip)
plot_map_overview <- function(cs, geo, min_n = 20) {
  if (!has_rows(cs)) return(skip_figure("map_overview", "no genome has a country"))
  low <- sprintf("< %d genomes", min_n)
  # powers of ten inside the data range (at least the range ends), so breaks and labels always match
  rng <- range(cs$n, na.rm = TRUE)
  brk <- 10^(floor(log10(rng[1])):ceiling(log10(rng[2])))
  brk <- brk[brk >= rng[1] & brk <= rng[2]]
  if (length(brk) < 2) brk <- unique(rng)
  ps <- list(choropleth(dplyr::transmute(cs, iso3, value = n), geo, "Genomes per country",
                        ggplot2::scale_fill_viridis_c(option = "mako", direction = -1, trans = "log10",
                                                      limits = rng, breaks = brk,
                                                      labels = format(brk, big.mark = ",", trim = TRUE),
                                                      guide = colourbar("Genomes")), NULL))
  if (any(!is.na(cs$median_year)))
    ps <- c(ps, list(choropleth(dplyr::transmute(cs, iso3, value = median_year), geo, "Median collection year",
                                ggplot2::scale_fill_viridis_c(option = "viridis", guide = colourbar("Year")), low)))
  if (any(!is.na(cs$pct_multidrug)))
    ps <- c(ps, list(choropleth(dplyr::transmute(cs, iso3, value = pct_multidrug), geo, "Multidrug genotype",
                                pct_fill("Genomes (%)"), low)))
  if (any(!is.na(cs$pct_invasive)))
    ps <- c(ps, list(choropleth(dplyr::transmute(cs, iso3, value = pct_invasive), geo, "Invasive isolates",
                                ggplot2::scale_fill_distiller(palette = "PuOr", direction = 1, limits = c(0, 100),
                                                              breaks = seq(0, 100, 25), guide = colourbar("Invasive (%)")), low)))
  patchwork::wrap_plots(ps, ncol = 2) + patchwork::plot_annotation(tag_levels = "A")
}

#' Map figure: % of genomes with each of the most prevalent drug classes, one tool
#' @param cp class presence matrix of the tool (sample + 0/1 class columns)
#' @param meta read_metadata() output; @param geo world_geometry()
#' @param min_n minimum genomes per country; @param n_classes number of classes mapped
#' @param tool tool name (for the skip message)
#' @return patchwork or NULL (skip)
plot_map_classes <- function(cp, meta, geo, min_n = 20, n_classes = 6, tool = "") {
  fig <- paste0("map_classes_", tool)
  if (!has_rows(cp) || !has_rows(meta)) return(skip_figure(fig, "class presence or metadata absent"))
  cls <- setdiff(names(cp), c("sample", "other"))
  top <- names(sort(colSums(cp[cls]), decreasing = TRUE))
  top <- utils::head(top[colSums(cp[top]) > 0], n_classes)
  df <- cp %>% dplyr::inner_join(dplyr::select(meta, sample, iso3), by = "sample")
  pct <- country_percent(df, top, min_n)
  if (!any(pct$n >= min_n)) return(skip_figure(fig, sprintf("no country with >= %d genomes", min_n)))
  map_percent_grid(pct, stats::setNames(stringr::str_to_sentence(top), top), geo, "Genomes with class (%)", min_n)
}

#' Per-country % laboratory non-susceptible (Resistant, Intermediate or Nonsusceptible) per antibiotic
#' @param pheno read_phenotypes() output; @param meta read_metadata(); @param drugs antibiotics
#' @param min_tested minimum tested isolates
#' @return tibble iso3, antibiotic, n_tested, pct_ns, value (NA below threshold)
country_nonsusceptible <- function(pheno, meta, drugs, min_tested = 10) {
  pheno %>% dplyr::filter(antibiotic %in% drugs) %>%
    dplyr::inner_join(dplyr::select(meta, sample, iso3), by = "sample") %>% dplyr::filter(!is.na(iso3)) %>%
    dplyr::group_by(iso3, antibiotic) %>%
    dplyr::summarise(n_tested = dplyr::n(), pct_ns = 100 * mean(phenotype != "Susceptible"), .groups = "drop") %>%
    dplyr::mutate(value = ifelse(n_tested >= min_tested, pct_ns, NA))
}

#' Map figure: laboratory non-susceptibility per antibiotic
#' @param ns country_nonsusceptible() output; @param geo world_geometry(); @param ab antibiotics table
#' @param drugs antibiotics in panel order; @param min_tested threshold used
#' @return patchwork or NULL (skip)
plot_map_phenotype <- function(ns, geo, ab, drugs, min_tested = 10) {
  if (!has_rows(ns) || all(is.na(ns$value))) return(skip_figure("map_phenotype", sprintf("no country with >= %d tested isolates", min_tested)))
  drugs <- intersect(drugs, unique(ns$antibiotic[!is.na(ns$value)]))
  grid_maps(purrr::map(drugs, ~ choropleth(
    ns %>% dplyr::filter(antibiotic == .x) %>% dplyr::select(iso3, value), geo, drug_labels(.x, ab),
    pct_fill("Non-susceptible (%)"), sprintf("< %d tested", min_tested), none_lab = "Not tested")))
}
