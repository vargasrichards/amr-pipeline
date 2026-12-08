# lineage.R - PopPUNK lineages (lineages/sample_lineages.tsv from bin/make_clusters.py): lineage sizes and AMR by
# lineage. A lineage is the external designation when PopPUNK gave one (e.g. GPSC31), else "PP<cluster>".

#' Read lineages/sample_lineages.tsv
#' @param path file path (NA / absent -> NULL)
#' @return tibble sample, species, lineage, cluster (Gubbins cluster id or NA), poppunk_cluster, mode; NULL if absent
read_sample_lineages <- function(path) {
  x <- read_tsv_chr(path)
  if (!has_rows(x)) return(NULL)
  for (c in c("species", "poppunk_cluster", "external_scheme", "external_cluster", "mode", "cluster"))
    if (!c %in% names(x)) x[[c]] <- NA_character_
  x %>% dplyr::mutate(lineage = dplyr::case_when(
      !is.na(external_cluster) ~ paste0(dplyr::coalesce(external_scheme, ""), external_cluster),
      !is.na(poppunk_cluster) ~ paste0("PP", poppunk_cluster), TRUE ~ NA_character_)) %>%
    dplyr::select(sample, species, lineage, cluster, poppunk_cluster, mode)
}

#' Read lineages/cluster_summary.tsv (Gubbins jobs per lineage)
#' @param path file path
read_cluster_summary <- function(path) {
  x <- read_tsv_chr(path)
  if (is.null(x)) return(NULL)
  num_cols(x, c("n_total", "n_used"))
}

#' Lineages ranked by size (most genomes first)
#' @param lin read_sample_lineages() output; @param top_n number kept
#' @return character vector of lineages
top_lineages <- function(lin, top_n = 20) {
  lin %>% dplyr::filter(!is.na(lineage)) %>% dplyr::count(lineage, sort = TRUE) %>%
    utils::head(top_n) %>% dplyr::pull(lineage)
}

#' Per-lineage tables for the lineage figure
#' @param lin lineages; @param calls resistance_calls() output (or NULL); @param cp class presence matrix of one
#'   tool (or NULL); @param top_n lineages kept; @param source genotype source used for the % R panel
#' @return list(size = tibble lineage, n; res = tibble lineage, drug, k, n, pct; cls = tibble lineage, drug_class,
#'   k, n, pct; lineages = ordered lineages)
lineage_tables <- function(lin, calls = NULL, cp = NULL, top_n = 20, source = NULL) {
  top <- top_lineages(lin, top_n)
  l <- dplyr::filter(lin, lineage %in% top)
  size <- dplyr::count(l, lineage)
  res <- NULL
  if (has_rows(calls)) {
    src <- source %||% intersect(c("AMRFinderPlus", "RGI"), unique(calls$source))[1]
    if (is.na(src)) src <- unique(calls$source)[1]
    res <- calls %>% dplyr::filter(source == src) %>% dplyr::inner_join(dplyr::select(l, sample, lineage), by = "sample") %>%
      dplyr::group_by(lineage, drug) %>% dplyr::summarise(k = sum(call %in% c("R", "I/NS")), n = dplyr::n(), .groups = "drop") %>%
      dplyr::mutate(pct = 100 * k / n, source = src)
  }
  cls <- NULL
  if (has_rows(cp)) {
    long <- tidyr::pivot_longer(cp, -sample, names_to = "drug_class", values_to = "present") %>%
      dplyr::inner_join(dplyr::select(l, sample, lineage), by = "sample")
    keep <- long %>% dplyr::group_by(drug_class) %>% dplyr::summarise(any = sum(present) > 0, .groups = "drop") %>%
      dplyr::filter(any, !drug_class %in% c("other", "efflux-multidrug")) %>% dplyr::pull(drug_class)
    cls <- long %>% dplyr::filter(drug_class %in% keep) %>% dplyr::group_by(lineage, drug_class) %>%
      dplyr::summarise(k = sum(present > 0), n = dplyr::n(), .groups = "drop") %>% dplyr::mutate(pct = 100 * k / n)
  }
  list(size = size, res = res, cls = cls, lineages = rev(top))
}

#' Heat-map panel of percentages (lineage rows x feature columns), labels inside tiles
#' @param df tibble lineage, <x>, pct; @param x column name; @param lineages y order; @param xlab_fun labeller
#' @param fill_name legend title; @param palette RColorBrewer sequential palette
heat_panel <- function(df, x, lineages, xlab_fun = identity, fill_name = "%", palette = "Reds") {
  df <- dplyr::mutate(df, lineage = factor(lineage, lineages))
  ggplot2::ggplot(df, ggplot2::aes(.data[[x]], lineage, fill = pct)) + ggplot2::geom_tile(colour = "white", linewidth = 0.3) +
    ggplot2::geom_text(ggplot2::aes(label = round(pct), colour = pct > 60), size = 1.8, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
    ggplot2::scale_fill_distiller(palette = palette, direction = 1, limits = c(0, 100), name = fill_name) +
    ggplot2::scale_x_discrete(labels = xlab_fun, position = "top") +
    ggplot2::labs(x = NULL, y = NULL) + theme_amr() +
    ggplot2::theme(axis.text.x.top = ggplot2::element_text(angle = 45, hjust = 0, vjust = 0),
                   axis.text.y = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                   axis.line = ggplot2::element_blank(), legend.position = "bottom",
                   legend.key.width = grid::unit(14, "pt"))
}

#' Figure: genomes per lineage (A), % resistant per antibiotic (B), drug-class prevalence (C), top lineages
#' @param lin lineages; @param calls resistance_calls() output or NULL; @param cp class presence of one tool or NULL
#' @param ab antibiotics table (labels) or NULL; @param top_n lineages shown
#' @return patchwork or NULL (skip)
plot_lineages <- function(lin, calls = NULL, cp = NULL, ab = NULL, top_n = 20) {
  if (!has_rows(lin) || all(is.na(lin$lineage))) return(skip_figure("lineages", "no PopPUNK lineages (run_poppunk = false?)"))
  t <- lineage_tables(lin, calls, cp, top_n)
  pA <- ggplot2::ggplot(dplyr::mutate(t$size, lineage = factor(lineage, t$lineages)), ggplot2::aes(n, lineage)) +
    ggplot2::geom_col(width = 0.75, fill = "grey40") +
    ggplot2::scale_x_continuous(labels = scales::label_comma(), expand = ggplot2::expansion(c(0, 0.05))) +
    ggplot2::labs(x = "Genomes", y = NULL) + theme_amr()
  lab_of <- function(x) if (is.null(ab)) stringr::str_to_sentence(x) else drug_labels(x, ab)
  panels <- list(pA)
  widths <- 1
  if (has_rows(t$res)) {
    panels <- c(panels, list(heat_panel(t$res, "drug", t$lineages, lab_of, "% R or I", "Reds")))
    widths <- c(widths, 0.3 + 0.22 * dplyr::n_distinct(t$res$drug))
  }
  if (has_rows(t$cls)) {
    panels <- c(panels, list(heat_panel(t$cls, "drug_class", t$lineages, stringr::str_to_sentence, "% with class", "Blues")))
    widths <- c(widths, 0.3 + 0.22 * dplyr::n_distinct(t$cls$drug_class))
  }
  combine_panels(panels, nrow = 1, widths = widths)
}

#' Long per-lineage table for the report (genomes, % R per antibiotic, class prevalence)
#' @param lin lineages; @param calls resistance calls or NULL; @param cp class presence of one tool or NULL
lineage_summary <- function(lin, calls = NULL, cp = NULL) {
  if (!has_rows(lin)) return(NULL)
  t <- lineage_tables(lin, calls, cp, top_n = Inf)
  dplyr::bind_rows(
    dplyr::transmute(t$size, lineage, measure = "genomes", feature = "", k = n, n = n, pct = 100),
    if (has_rows(t$res)) dplyr::transmute(t$res, lineage, measure = paste0("pct_R_or_I_", source), feature = drug, k, n, pct),
    if (has_rows(t$cls)) dplyr::transmute(t$cls, lineage, measure = "pct_with_class", feature = drug_class, k, n, pct))
}
