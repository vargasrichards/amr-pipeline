# compare.R - genotype (RGI, AMRFinderPlus) vs laboratory phenotype, by country and time.

#' Marker and lab-resistance frequency per source x drug x country x year bin
#'
#' @param states genotype_states() output (tool, sample, drug, state, marker)
#' @param meta read_metadata() output after add_year_bins()
#' @param pheno read_phenotypes() output
#' @param min_n minimum genomes (genotype) or tested isolates (lab) per cell
#' @return tibble source, drug, country, bin, mid, k, n, pct, lo, hi (Wilson 95%)
frequency_by_country_time <- function(states, meta, pheno, min_n = 10) {
  m <- dplyr::select(meta, sample, country, bin, mid) %>% dplyr::filter(!is.na(country))
  geno <- states %>% dplyr::inner_join(m, by = "sample") %>% dplyr::rename(source = tool) %>%
    prevalence_by(marker, source, drug, country, bin, mid, min_n = min_n)
  lab <- if (has_rows(pheno)) pheno %>% dplyr::filter(antibiotic %in% unique(states$drug)) %>%
    dplyr::inner_join(m, by = "sample") %>%
    dplyr::mutate(source = "Lab resistant", drug = antibiotic, res = phenotype == "Resistant") %>%
    prevalence_by(res, source, drug, country, bin, mid, min_n = min_n) else NULL
  dplyr::bind_rows(geno, lab)
}

#' Line plot of marker and lab-resistance frequency through time, faceted country x drug (Wilson ribbons)
#' @param freq frequency_by_country_time() output
#' @param ab read_antibiotics() table (drug labels)
#' @param min_bins keep countries with at least this many genotype bins per drug
#' @param max_countries keep at most this many countries (most genomes first)
#' @param dodge horizontal offset (years) for the two tools so coincident lines stay visible
#' @param drugs antibiotics in facet order (default: order of appearance)
#' @return ggplot, or NULL (skip) when no country qualifies
plot_frequency_by_country <- function(freq, ab, min_bins = 2, max_countries = 12, dodge = 0.6, drugs = NULL) {
  fig <- "trend_by_country"
  if (!has_rows(freq)) return(skip_figure(fig, "no country x year cell reaches the minimum size"))
  geno <- dplyr::filter(freq, source %in% GENO_SOURCES)
  ndrug <- dplyr::n_distinct(geno$drug)
  ref_tool <- intersect(TOOLS, unique(geno$source))[1]
  keep <- geno %>% dplyr::filter(source == ref_tool) %>% dplyr::count(country) %>%
    dplyr::filter(n >= min_bins * ndrug) %>% dplyr::pull(country)
  if (!length(keep)) return(skip_figure(fig, sprintf("no country with >= %d year bins", min_bins)))
  ord <- geno %>% dplyr::filter(source == ref_tool, country %in% keep) %>% dplyr::group_by(country) %>%
    dplyr::summarise(n = sum(n) / ndrug, .groups = "drop") %>% dplyr::arrange(-n) %>%
    utils::head(max_countries) %>% dplyr::pull(country)
  drugs <- intersect(drugs %||% unique(freq$drug), unique(freq$drug))
  d <- freq %>% dplyr::filter(country %in% ord) %>%
    dplyr::mutate(country = factor(country, ord),
                  drug = factor(drug_labels(drug, ab), drug_labels(drugs, ab)),
                  source = factor(source, names(SOURCE_COLOURS)),
                  x = mid + c(RGI = -dodge, AMRFinderPlus = dodge, `CDC PBP (meningitis)` = -dodge / 2,
                              `CDC PBP (non-meningitis)` = dodge / 2, `Lab resistant` = 0)[as.character(source)])
  ggplot2::ggplot(d, ggplot2::aes(x, pct, colour = source, fill = source, group = source)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
    ggplot2::geom_line(linewidth = 0.45) + ggplot2::geom_point(size = 0.9) +
    ggplot2::facet_grid(country ~ drug) +
    ggplot2::scale_colour_manual(values = SOURCE_COLOURS, name = NULL, drop = TRUE) +
    ggplot2::scale_fill_manual(values = SOURCE_COLOURS, name = NULL, drop = TRUE) +
    ggplot2::scale_y_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
    ggplot2::scale_x_continuous(breaks = seq(1950, 2050, 10)) +
    ggplot2::labs(x = "Collection year", y = "Genomes with marker or lab resistant (%)") +
    theme_amr() + ggplot2::theme(legend.position = "top", legend.justification = "left",
                                 panel.spacing.y = grid::unit(7, "pt"))
}

#' Share of genotype states among laboratory-resistant isolates per drug x tool x country x bin
#' @param states genotype_states() output; @param meta metadata with year bins; @param pheno phenotypes
#' @param min_res minimum resistant isolates per cell
#' @return tibble drug, tool, country, bin, state, n, n_res, prop (prop sums to 1 within a cell)
resistant_state_shares <- function(states, meta, pheno, min_res = 5) {
  if (!has_rows(pheno) || !has_rows(meta)) return(NULL)
  res <- pheno %>% dplyr::filter(antibiotic %in% unique(states$drug), phenotype == "Resistant") %>%
    dplyr::transmute(sample, drug = antibiotic) %>%
    dplyr::inner_join(dplyr::select(meta, sample, country, bin), by = "sample") %>% dplyr::filter(!is.na(country))
  res %>% dplyr::inner_join(states, by = c("sample", "drug"), relationship = "many-to-many") %>%
    dplyr::count(drug, tool, country, bin, state) %>%
    dplyr::group_by(drug, tool, country, bin) %>% dplyr::mutate(n_res = sum(n), prop = n / n_res) %>%
    dplyr::ungroup() %>% dplyr::filter(n_res >= min_res)
}

#' Stacked bars of genotype states among lab-resistant isolates, faceted country x (drug / tool)
#' @param shares resistant_state_shares() output
#' @param colours state_colours() output
#' @param ab read_antibiotics() table
#' @param bin_width year-bin width used
#' @param max_countries keep at most this many countries (most cells first)
#' @param drugs antibiotics in facet order (default: order of appearance)
#' @return ggplot, or NULL (skip)
plot_resistant_states <- function(shares, colours, ab, bin_width = 5, max_countries = 12, drugs = NULL) {
  fig <- "resistant_states"
  if (!has_rows(shares)) return(skip_figure(fig, "no country x year cell with enough lab-resistant isolates"))
  ord <- shares %>% dplyr::distinct(country, drug, bin) %>% dplyr::count(country, sort = TRUE) %>%
    utils::head(max_countries) %>% dplyr::pull(country)
  present <- intersect(names(colours), unique(shares$state))
  drugs <- intersect(drugs %||% unique(shares$drug), unique(shares$drug))
  d <- shares %>% dplyr::filter(country %in% ord) %>%
    dplyr::mutate(mid = bin + (bin_width - 1) / 2, state = factor(state, rev(names(colours))),
                  drug = factor(drug_labels(drug, ab), drug_labels(drugs, ab)),
                  tool = factor(tool, intersect(GENO_SOURCES, unique(tool))), country = factor(country, ord))
  ntot <- dplyr::distinct(d, drug, tool, country, mid, n_res)
  ggplot2::ggplot(d, ggplot2::aes(mid, prop, fill = state)) +
    ggplot2::geom_col(width = bin_width * 0.9, colour = "white", linewidth = 0.15) +
    ggplot2::geom_text(data = ntot, ggplot2::aes(mid, 1.03, label = n_res), inherit.aes = FALSE,
                       size = 1.6, angle = 90, hjust = 0, colour = "black") +
    ggh4x::facet_nested(country ~ drug + tool, nest_line = ggplot2::element_line(linewidth = 0.3)) +
    ggplot2::scale_fill_manual(values = colours, breaks = present, name = NULL) +
    ggplot2::scale_y_continuous(breaks = c(0, 0.5, 1), limits = c(0, 1.3), expand = ggplot2::expansion(c(0, 0))) +
    ggplot2::scale_x_continuous(breaks = seq(1950, 2050, 10)) +
    ggplot2::labs(x = "Collection year", y = "Share of lab-resistant isolates") +
    theme_amr() + ggplot2::theme(legend.position = "bottom", legend.justification = "left",
                                 axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5),
                                 panel.spacing.x = grid::unit(8, "pt"), panel.spacing.y = grid::unit(6, "pt")) +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 3, byrow = FALSE))
}

#' Pooled % of lab-resistant isolates carrying a marker, per drug and tool (with Wilson 95% interval)
#' @param states genotype_states() output; @param pheno read_phenotypes() output
#' @return tibble drug, tool, n_resistant, k, pct, lo, hi
resistant_marker_summary <- function(states, pheno) {
  if (!has_rows(pheno) || !has_rows(states)) return(NULL)
  pheno %>% dplyr::filter(antibiotic %in% unique(states$drug), phenotype == "Resistant") %>%
    dplyr::transmute(sample, drug = antibiotic) %>%
    dplyr::inner_join(states, by = c("sample", "drug"), relationship = "many-to-many") %>%
    prevalence_by(marker, drug, tool) %>% dplyr::rename(n_resistant = n)
}
