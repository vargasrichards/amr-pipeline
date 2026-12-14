# dynamics.R - how a population changes through time at one location: the resistant fraction of each lineage
# per collection-year bin, and - where phyloAMR has reconstructed ancestry on the ClonalFrame2 trees - a
# Muller plot of the resistance clades inside each lineage. With composition.R's stacked area these are the
# panels of the lineage_dynamics figure.
#
# The panels share composition_assign()'s grouping (top groups at the location, the rest "Other") and the
# PNWColors palette, so a band of the area plot and a line of the resistance panel are the same isolates.
#
# Ancestry: PopPUNK lineages are a flat partition, so the only reconstructed ancestry in the pipeline is
# within a lineage - phyloAMR (corHMM) ancestral state reconstruction on each lineage's ClonalFrame2 tree
# (modules/phylo.nf, needs --run_phylo). Each tip of those trees is assigned to a gain event: a phylogenetic
# cluster ("cluster_<node>", resistance that spread), a singleton (an independent emergence) or neither (the
# susceptible background). The Muller plot nests those identities inside their lineage; lineages themselves
# are siblings, not ancestors of one another, so they hang off one root.

#' Root identity of the Muller ancestry (the whole population; carries no isolates of its own)
MULLER_ROOT <- "Population"

#' Read phylo/phyloamr_clusters.tsv (one row per drug x tip of a lineage's ClonalFrame2 tree)
#' @param path file path (NA / absent -> NULL)
#' @return tibble phylo_cluster, drug, sample, asr_cluster; NULL when absent or without the needed columns
read_phyloamr_clusters <- function(path) {
  x <- read_tsv_chr(path)
  if (!has_rows(x) || !all(c("cluster", "drug", "tip_name", "asr_cluster") %in% names(x))) return(NULL)
  x %>% dplyr::transmute(phylo_cluster = cluster, drug, sample = tip_name, asr_cluster) %>%
    dplyr::filter(!is.na(sample), sample != "", !is.na(asr_cluster))
}

#' Resistant fraction of each group through time at one location
#'
#' Cells (group x year bin) with fewer than `min_cell` isolates are dropped and a group is kept only where it
#' still has two bins, so a line is never drawn through single genomes. "All isolates" is the same quantity
#' over every isolate of the bin. Each point carries its Wilson 95% interval, and each group its own shape,
#' because neighbouring lineages take neighbouring colours of the shared palette. Antibiotics default to the `max_drugs` with prevalence closest to 50% among
#' the isolates shown (those that vary; a drug at 0% or 100% everywhere has no trend to see).
#' @param ci composition_input() output; @param calls resistance_calls() output
#' @param drugs antibiotics to show (character vector / NULL = automatic)
#' @param location,width,min_year,min_n,top_n passed to composition_assign()
#' @param min_cell minimum isolates in a group x bin cell; @param max_drugs antibiotics kept automatically
#' @param source genotype source for the calls (default: AMRFinderPlus, else RGI)
#' @return tibble location, drug, group, bin, mid, bin_lab, k, n, pct, lo, hi (Wilson 95%), source; NULL when
#'   nothing is left
resistance_over_time <- function(ci, calls, drugs = NULL, location = NULL, width = 5, min_year = 1990,
                                 min_n = 10, top_n = 10, min_cell = 3, max_drugs = 4, source = NULL) {
  a <- composition_assign(ci, location, width, min_year, min_n, top_n)
  if (is.null(a) || !has_rows(calls)) return(NULL)
  src <- source %||% intersect(c("AMRFinderPlus", "RGI"), unique(calls$source))[1]
  if (is.na(src)) src <- unique(calls$source)[1]
  x <- calls %>% dplyr::filter(source == src) %>% dplyr::select(sample, drug, call) %>%
    dplyr::inner_join(a, by = "sample", relationship = "many-to-many")
  if (!has_rows(x)) return(NULL)
  keep <- if (length(drugs)) intersect(drugs, unique(x$drug)) else {
    o <- x %>% dplyr::group_by(drug) %>%
      dplyr::summarise(k = sum(call %in% c("R", "I/NS")), n = dplyr::n(), .groups = "drop") %>%
      dplyr::filter(k > 0, k < n) %>% dplyr::arrange(abs(100 * k / n - 50))
    utils::head(o$drug, max_drugs)
  }
  if (!length(keep)) return(NULL)
  x <- dplyr::filter(x, drug %in% keep)
  res <- function(df) dplyr::summarise(df, k = sum(call %in% c("R", "I/NS")), n = dplyr::n(), .groups = "drop")
  per <- x %>% dplyr::group_by(location, drug, group, bin, mid, bin_lab) %>% res() %>%
    dplyr::filter(n >= min_cell) %>%
    dplyr::group_by(drug, group) %>% dplyr::filter(dplyr::n_distinct(bin) >= 2) %>% dplyr::ungroup()
  all <- x %>% dplyr::group_by(location, drug, bin, mid, bin_lab) %>% res() %>%
    dplyr::mutate(group = "All isolates")
  out <- dplyr::bind_rows(per, all)
  dplyr::bind_cols(out, wilson_ci(out$k, out$n)) %>% dplyr::mutate(source = src) %>%
    dplyr::select(location, drug, group, bin, mid, bin_lab, k, n, pct, lo, hi, source) %>%
    dplyr::arrange(drug, group, bin)
}

#' Point shapes that stay apart in a line plot (recycled when there are more groups)
DYNAMICS_SHAPES <- c(16, 17, 15, 18, 8, 4, 3, 1, 2, 0, 5, 6)

#' Figure: resistant fraction of each group through time, one panel per antibiotic
#' @param rot resistance_over_time() output; @param ab antibiotics table (labels) or NULL
#' @param palette PNWColors palette name; @param levels group order (composition_levels(); NULL = by size)
#' @param cols named colours to use (NULL = composition_colours())
#' @return ggplot or NULL (skip)
plot_resistance_time <- function(rot, ab = NULL, palette = "Sunset2", levels = NULL, cols = NULL) {
  if (!has_rows(rot)) return(skip_figure("resistance_time", "no group with enough isolates in two year bins"))
  groups <- setdiff(unique(rot$group), "All isolates")
  lv <- c(if (is.null(levels)) groups else intersect(levels, groups), "All isolates")
  grp <- setdiff(lv, "All isolates")
  cols <- c(if (is.null(cols)) composition_colours(grp, palette) else
              c(cols[intersect(grp, names(cols))], composition_colours(setdiff(grp, names(cols)), palette)),
            stats::setNames("black", "All isolates"))
  if (!all(c("lo", "hi") %in% names(rot))) rot <- dplyr::mutate(rot, lo = pct, hi = pct)
  d <- dplyr::mutate(rot, group = factor(group, lv), drug = factor(drug, unique(drug)))
  lab <- if (is.null(ab)) stringr::str_to_sentence(levels(d$drug)) else drug_labels(levels(d$drug), ab)
  ggplot2::ggplot(d, ggplot2::aes(mid, pct, colour = group)) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = lo, ymax = hi), linewidth = 0.25, alpha = 0.55,
                            show.legend = FALSE) +
    ggplot2::geom_line(linewidth = 0.4) +
    ggplot2::geom_point(ggplot2::aes(shape = group), size = 1.2) +
    ggplot2::scale_shape_manual(values = rep_len(DYNAMICS_SHAPES, length(lv)), name = NULL, drop = FALSE) +
    ggplot2::facet_wrap(~ drug, nrow = 1, labeller = ggplot2::as_labeller(stats::setNames(lab, levels(d$drug)))) +
    ggplot2::scale_colour_manual(values = cols, name = NULL, drop = FALSE) +
    ggplot2::scale_x_continuous(breaks = sort(unique(d$mid)),
                                labels = d$bin_lab[match(sort(unique(d$mid)), d$mid)]) +
    ggplot2::coord_cartesian(ylim = c(0, 100)) +
    ggplot2::labs(x = "Collection year", y = "Isolates R or I (%)") + theme_amr() +
    ggplot2::theme(legend.position = "right", legend.key.size = grid::unit(7, "pt"),
                   axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

#' Muller identity of each tip of the phyloAMR trees: lineage background, spread clade or emergence
#'
#' Clades are numbered within their lineage, largest first ("PP39 C1"); the singletons of a lineage are
#' pooled ("PP39 emergences") because each is one isolate; everything else (susceptible tips, and tips that
#' reverted to susceptible) stays on the lineage background.
#' @param pac read_phyloamr_clusters() output; @param lin read_sample_lineages() output
#' @param drug antibiotic ("" / NULL = the one with the most isolates in spread clades)
#' @return tibble sample, lineage, drug, asr_cluster, kind (background|clade|emergence), identity; NULL if none
muller_identities <- function(pac, lin, drug = NULL) {
  if (!has_rows(pac) || !has_rows(lin)) return(NULL)
  p <- pac %>% dplyr::inner_join(dplyr::select(lin, sample, lineage), by = "sample") %>%
    dplyr::filter(!is.na(lineage))
  if (!has_rows(p)) return(NULL)
  dr <- if (!is.null(drug) && nzchar(drug)) drug else {
    o <- dplyr::count(dplyr::filter(p, grepl("^cluster_", asr_cluster)), drug, sort = TRUE)
    if (!nrow(o)) return(NULL)
    o$drug[1]
  }
  p <- dplyr::filter(p, drug == dr)
  if (!has_rows(p)) return(NULL)
  idx <- p %>% dplyr::filter(grepl("^cluster_", asr_cluster)) %>%
    dplyr::count(lineage, asr_cluster, sort = TRUE) %>%
    dplyr::group_by(lineage) %>%
    dplyr::mutate(identity = sprintf("%s C%d", lineage, dplyr::row_number())) %>%
    dplyr::ungroup() %>% dplyr::select(lineage, asr_cluster, identity)
  p %>% dplyr::left_join(idx, by = c("lineage", "asr_cluster")) %>%
    dplyr::mutate(kind = dplyr::case_when(!is.na(identity) ~ "clade",
                                          asr_cluster == "singleton" ~ "emergence",
                                          TRUE ~ "background"),
                  identity = dplyr::case_when(kind == "clade" ~ identity,
                                              kind == "emergence" ~ paste(lineage, "emergences"),
                                              TRUE ~ lineage)) %>%
    dplyr::transmute(sample, lineage, drug = dr, asr_cluster, kind, identity)
}

#' Ancestry edges and per-bin populations for ggmuller
#'
#' Only genomes on the phyloAMR trees are counted (modules/phylo.nf subsamples each lineage to
#' phylo_max_genomes), so the plot is the ancestry-resolved subsample, not every isolate.
#' @param pac read_phyloamr_clusters() output; @param lin lineages; @param meta metadata (sample, year, country)
#' @param drug antibiotic ("" / NULL = automatic); @param width,min_year year bins
#' @param location country ("" / NULL = every location); @param top_n lineages kept (largest first)
#' @return list(drug, edges, pop, lineages, bins, ids) or NULL
muller_tables <- function(pac, lin, meta, drug = NULL, width = 5, min_year = 1990, location = NULL, top_n = 10) {
  ids <- muller_identities(pac, lin, drug)
  if (is.null(ids) || !has_rows(meta) || !all(c("sample", "year") %in% names(meta))) return(NULL)
  x <- dplyr::inner_join(ids, dplyr::select(meta, sample, year, dplyr::any_of("country")), by = "sample")
  if (!is.null(location) && nzchar(location) && "country" %in% names(x)) x <- dplyr::filter(x, country == location)
  x <- add_year_bins(x, width = width, min_year = min_year)
  if (!has_rows(x)) return(NULL)
  lins <- utils::head(dplyr::count(x, lineage, sort = TRUE)$lineage, top_n)
  x <- dplyr::filter(x, lineage %in% lins)
  if (!has_rows(x)) return(NULL)
  edges <- dplyr::bind_rows(
    tibble::tibble(Parent = MULLER_ROOT, Identity = lins),
    x %>% dplyr::filter(kind != "background") %>% dplyr::distinct(Parent = lineage, Identity = identity))
  pop <- x %>% dplyr::count(Generation = mid, Identity = identity, name = "Population") %>%
    tidyr::complete(Generation = sort(unique(x$mid)), Identity = c(MULLER_ROOT, edges$Identity),
                    fill = list(Population = 0))
  list(drug = x$drug[1], edges = edges, pop = pop, lineages = lins,
       bins = dplyr::distinct(x, bin, mid, bin_lab), ids = x)
}

#' Colours of the Muller identities: the lineage's composition colour, its clades in darker shades
#' @param mt muller_tables() output; @param palette PNWColors palette name
#' @param cols named lineage colours to reuse (NULL = composition_colours() over the lineages shown)
#' @return named character vector of colours
muller_colours <- function(mt, palette = "Sunset2", cols = NULL) {
  base <- if (is.null(cols)) composition_colours(mt$lineages, palette) else
    c(cols[intersect(mt$lineages, names(cols))], composition_colours(setdiff(mt$lineages, names(cols)), palette))
  out <- c(stats::setNames("grey95", MULLER_ROOT), base)
  for (l in mt$lineages) {
    ch <- sort(unique(mt$edges$Identity[mt$edges$Parent == l]))
    if (!length(ch)) next
    sh <- grDevices::colorRampPalette(c(base[[l]], "grey15"))(length(ch) + 2)[seq_along(ch) + 1]
    out <- c(out, stats::setNames(sh, ch))
  }
  out
}

#' Figure: Muller plot of the resistance clades inside each lineage (frequencies on [0, 1])
#'
#' Bands are stacked by ancestry (ggmuller::get_Muller_df): a clade is drawn inside the lineage it arose in.
#' @param mt muller_tables() output; @param palette PNWColors palette name
#' @param cols named lineage colours to reuse (NULL = its own)
#' @return ggplot or NULL (skip)
plot_muller <- function(mt, palette = "Sunset2", cols = NULL) {
  if (is.null(mt) || !has_rows(mt$pop)) return(skip_figure("muller", "no phyloAMR ancestry (run_phylo = false?)"))
  if (!requireNamespace("ggmuller", quietly = TRUE)) return(skip_figure("muller", "ggmuller is not installed"))
  if (dplyr::n_distinct(mt$pop$Generation) < 2) return(skip_figure("muller", "fewer than 2 year bins"))
  md <- ggmuller::get_Muller_df(as.data.frame(mt$edges), as.data.frame(mt$pop),
                                add_zeroes = TRUE, smooth_start_points = TRUE)
  cols <- muller_colours(mt, palette, cols)
  brk <- setdiff(names(cols), MULLER_ROOT)
  ggplot2::ggplot(md, ggplot2::aes(Generation, Frequency, group = Group_id, fill = Identity)) +
    ggplot2::geom_area(colour = "white", linewidth = 0.1) +
    ggplot2::scale_fill_manual(values = cols, breaks = brk, name = "Lineage / clade") +
    ggplot2::scale_y_continuous(expand = c(0, 0), labels = scales::label_percent(accuracy = 1)) +
    ggplot2::scale_x_continuous(breaks = mt$bins$mid, labels = mt$bins$bin_lab, expand = c(0, 0),
                                guide = ggplot2::guide_axis(check.overlap = TRUE)) +
    ggplot2::labs(x = "Collection year", y = "Isolates") + theme_amr() +
    ggplot2::theme(legend.position = "right", legend.key.size = grid::unit(7, "pt"))
}

#' Lineage whose tree the dynamics figure shows: the one with most tips in the Muller panel
#' @param mt muller_tables() output or NULL
#' @param trees load_trees() output (list(medoid, dated, dates)), a bare named list of trees, or NULL
#' @param cluster cluster id to force ("" / NULL = automatic)
#' @return cluster id or NA
dynamics_tree_cluster <- function(mt, trees, cluster = NULL) {
  have <- if (is.list(trees) && !is.null(names(trees)) && all(c("medoid", "dated") %in% names(trees)))
    unique(c(names(trees$dated), names(trees$medoid))) else names(trees)
  if (!length(have)) return(NA_character_)
  if (!is.null(cluster) && nzchar(cluster)) {
    hit <- have[cluster_label(have) == cluster_label(cluster)]
    return(if (length(hit)) hit[1] else NA_character_)
  }
  if (is.null(mt)) return(have[1])
  for (l in mt$lineages) {
    hit <- have[cluster_label(have) == l]
    if (length(hit)) return(hit[1])
  }
  have[1]
}

#' The tree and node dates of one cluster: the BactDating tree where there is one, else the medoid tree
#' @param trees load_trees() output; @param cluster cluster id (NA -> nothing)
#' @return list(tree, dates) with NULL entries when absent
dynamics_tree <- function(trees, cluster) {
  if (is.null(trees) || is.na(cluster)) return(list(tree = NULL, dates = NULL))
  if (!all(c("medoid", "dated") %in% names(trees))) return(list(tree = trees[[cluster]], dates = NULL))
  if (!is.null(trees$dated[[cluster]])) return(list(tree = trees$dated[[cluster]], dates = trees$dates[[cluster]]))
  list(tree = trees$medoid[[cluster]], dates = NULL)
}

#' Figure: composition (A), resistance through time (B), the lineage's tree (C) and the Muller plot (D)
#' @param comp composition_over_time() output; @param rot resistance_over_time() output
#' @param mt muller_tables() output or NULL; @param group grouping name (COMPOSITION_GROUPS)
#' @param palette PNWColors palette name; @param ab antibiotics table (labels) or NULL
#' @param tree ape::phylo of one lineage or NULL; @param traits phyloamr_traits.tsv or NULL
#' @param tree_cluster cluster id of `tree` (axis label)
#' @param tree_dates node dates of `tree` (BactDating) or NULL: then the tree panel is on a time axis
#' @param annot tree_annotation() output or NULL: the S/R, origin and class-burden columns of the tree panel
#' @return patchwork or NULL (skip)
plot_lineage_dynamics <- function(comp, rot, mt = NULL, group = "lineage", palette = "Sunset2", ab = NULL,
                                  tree = NULL, traits = NULL, tree_cluster = NULL, tree_dates = NULL,
                                  annot = NULL) {
  # one palette over every lineage any panel shows, so a lineage keeps its colour across the panels
  lv <- if (has_rows(comp)) composition_levels(comp) else character()
  cols <- composition_colours(unique(c(setdiff(lv, "Other"), mt$lineages, if ("Other" %in% lv) "Other")), palette)
  pA <- plot_composition_area(comp, group, palette, cols)
  pB <- plot_resistance_time(rot, ab, palette, if (length(lv)) lv else NULL, cols)
  pC <- if (is.null(tree)) NULL else
    plot_lineage_tree(tree, traits, mt$ids, mt$drug, tree_cluster, muller_colours(mt, palette, cols),
                      tree_dates, annot = annot)
  pD <- plot_muller(mt, palette, cols)
  if (all(vapply(list(pA, pB, pC, pD), is.null, TRUE)))
    return(skip_figure("lineage_dynamics", "no panel could be drawn"))
  combine_panels(list(pA, pB, pC, pD), ncol = 1)
}

#' Figure: the effective population size of each lineage through time (mlesky skygrid, bin/ne_history.R)
#'
#' Ne is plotted on a log axis because a skygrid spans orders of magnitude; the band is the parametric
#' bootstrap interval where there is one. Lineages share the palette of the other dynamics panels.
#' @param ne phylo/ne.tsv (cluster, time, ne, lower, upper); @param cols named colours or NULL
#' @param top_n lineages drawn, largest tree first; @param palette PNWColors palette for lineages without one
#' @return ggplot or NULL (skip)
plot_ne_history <- function(ne, cols = NULL, top_n = 8, palette = "Sunset2") {
  if (!has_rows(ne) || !all(c("cluster", "time", "ne") %in% names(ne)))
    return(skip_figure("ne_history", "no mlesky Ne history (run_ne = false?)"))
  d <- dplyr::filter(ne, is.finite(time), is.finite(ne), ne > 0)
  if (!nrow(d)) return(skip_figure("ne_history", "no finite Ne estimate"))
  size <- dplyr::summarise(dplyr::group_by(d, cluster), n = max(n_tips %||% 0), .groups = "drop")
  keep <- utils::head(size$cluster[order(-size$n)], top_n)
  d <- dplyr::mutate(dplyr::filter(d, cluster %in% keep), lineage = cluster_label(cluster))
  # a lineage with a tree need not be in the Muller plot: keep its colour where there is one and take the
  # rest from the same palette, so no line is left without one
  lin <- sort(unique(d$lineage))
  fall <- composition_colours(lin, palette)        # over every lineage here, so the two sets do not collide
  pal <- c(cols[intersect(lin, names(cols))], fall[setdiff(lin, names(cols))])
  band <- if (all(c("lower", "upper") %in% names(d)))
    dplyr::filter(d, is.finite(lower), is.finite(upper), lower > 0) else d[0, ]
  ggplot2::ggplot(d, ggplot2::aes(time, ne, colour = lineage)) +
    (if (nrow(band)) ggplot2::geom_ribbon(data = band,
                                          ggplot2::aes(ymin = lower, ymax = upper, fill = lineage),
                                          alpha = 0.12, colour = NA, show.legend = FALSE) else NULL) +
    ggplot2::geom_line(linewidth = 0.4) +
    (if (length(pal)) ggplot2::scale_colour_manual(values = pal, name = NULL) else
      ggplot2::scale_colour_discrete(name = NULL)) +
    (if (length(pal)) ggplot2::scale_fill_manual(values = pal, guide = "none") else
      ggplot2::scale_fill_discrete(guide = "none")) +
    ggplot2::scale_y_log10() + ggplot2::labs(x = "Year", y = "Ne") + theme_amr() +
    ggplot2::theme(legend.position = "right", legend.key.size = grid::unit(7, "pt"))
}
