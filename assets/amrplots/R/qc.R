# qc.R - assembly discovery and quality-control figures (discover/candidates.tsv, qc/qc_summary.tsv).

QC_COLOURS <- c(pass = "#2b6c9e", fail = "#c0392b")
SOURCE_LABELS <- c(ncbi = "NCBI", bvbrc = "BV-BRC", `ncbi;bvbrc` = "Both")
FAIL_LABELS <- c(completeness = "Completeness", contamination = "Contamination", contigs = "Contigs", n50 = "N50",
                 length = "Length", gc = "GC", n_fraction = "N fraction", skani_species = "skani species",
                 ani_failed = "ANI failed", atypical = "Atypical", species_filter = "Species filter", no_checkm = "No CheckM")

#' Panel: candidate assemblies per source, stacked by quality tier
#' @param cand read_candidates() output
#' @return ggplot or NULL (skip)
plot_candidates <- function(cand) {
  if (!has_rows(cand)) return(skip_figure("qc_overview (candidates)", "discover/candidates.tsv absent"))
  d <- cand %>% dplyr::mutate(
    source = dplyr::recode(tidyr::replace_na(sources, "unknown"), !!!SOURCE_LABELS),
    tier = factor(tidyr::replace_na(tier, "unassessed"), rev(names(TIER_COLOURS)))) %>%
    dplyr::count(source, tier)
  d$source <- factor(d$source, unique(c(intersect(SOURCE_LABELS, d$source), d$source)))
  ggplot2::ggplot(d, ggplot2::aes(source, n, fill = tier)) + ggplot2::geom_col(width = 0.7) +
    ggplot2::scale_fill_manual(values = TIER_COLOURS, breaks = names(TIER_COLOURS), name = "Tier",
                               labels = function(x) sub("_", "-", stringr::str_to_sentence(x))) +
    ggplot2::scale_y_continuous(labels = scales::label_comma(), breaks = int_breaks, expand = ggplot2::expansion(c(0, 0.05))) +
    ggplot2::labs(x = "Source", y = "Assemblies") + theme_amr()
}

#' Panel: genomes failing QC by reason (a genome can fail for several reasons)
#' @param qc read_qc_summary() output
#' @return ggplot or NULL (skip)
plot_fail_reasons <- function(qc) {
  if (!has_rows(qc)) return(skip_figure("qc_overview (fail reasons)", "qc/qc_summary.tsv absent"))
  r <- qc %>% dplyr::filter(qc_status == "fail", !is.na(fail_reasons)) %>%
    tidyr::separate_rows(fail_reasons, sep = ";") %>% dplyr::count(fail_reasons)
  if (!nrow(r)) return(skip_figure("qc_overview (fail reasons)", "no genome failed QC"))
  lab <- ifelse(r$fail_reasons %in% names(FAIL_LABELS), FAIL_LABELS[r$fail_reasons],
                stringr::str_to_sentence(gsub("_", " ", r$fail_reasons)))
  r <- dplyr::mutate(r, fail_reasons = factor(lab, lab[order(n)]))
  ggplot2::ggplot(r, ggplot2::aes(n, fail_reasons)) + ggplot2::geom_col(width = 0.7, fill = QC_COLOURS[["fail"]]) +
    ggplot2::scale_x_continuous(labels = scales::label_comma(), breaks = int_breaks, expand = ggplot2::expansion(c(0, 0.05))) +
    ggplot2::labs(x = "Genomes failing QC", y = NULL) + theme_amr()
}

#' Panel: CheckM completeness vs contamination, coloured by QC status, with threshold lines
#' @param qc read_qc_summary() output
#' @param min_completeness,max_contamination thresholds drawn as dashed lines
#' @return ggplot or NULL (skip)
plot_completeness_contamination <- function(qc, min_completeness = 90, max_contamination = 5) {
  d <- if (has_rows(qc)) dplyr::filter(qc, !is.na(completeness), !is.na(contamination)) else NULL
  if (!has_rows(d)) return(skip_figure("qc_overview (CheckM)", "no completeness/contamination values"))
  d <- dplyr::mutate(d, qc_status = factor(qc_status, names(QC_COLOURS))) %>% dplyr::arrange(dplyr::desc(qc_status))
  ggplot2::ggplot(d, ggplot2::aes(completeness, contamination, colour = qc_status)) +
    ggplot2::geom_vline(xintercept = min_completeness, linetype = "dashed", linewidth = 0.3) +
    ggplot2::geom_hline(yintercept = max_contamination, linetype = "dashed", linewidth = 0.3) +
    ggplot2::geom_point(size = if (nrow(d) > 500) 0.6 else 1.5, alpha = if (nrow(d) > 500) 0.4 else 0.8, stroke = 0) +
    ggplot2::scale_colour_manual(values = QC_COLOURS, guide = "none") +
    ggplot2::labs(x = "Completeness (%)", y = "Contamination (%)") + theme_amr()
}

#' Panel: genome length and GC distributions (histograms stacked by QC status)
#' @param qc read_qc_summary() output
#' @return ggplot or NULL (skip)
plot_length_gc <- function(qc) {
  if (!has_rows(qc) || all(is.na(qc$length))) return(skip_figure("qc_overview (length/GC)", "no length values"))
  d <- qc %>% dplyr::transmute(qc_status = factor(qc_status, names(QC_COLOURS)),
                               `Length (Mb)` = length / 1e6, `GC (%)` = gc) %>%
    tidyr::pivot_longer(-qc_status, names_to = "metric", values_to = "value") %>% dplyr::filter(!is.na(value)) %>%
    dplyr::mutate(metric = factor(metric, c("Length (Mb)", "GC (%)")))
  ggplot2::ggplot(d, ggplot2::aes(value, fill = qc_status)) +
    ggplot2::geom_histogram(bins = max(10, min(40, round(nrow(qc) / 2))), colour = NA) +
    ggplot2::facet_wrap(~ metric, scales = "free", strip.position = "bottom") +
    ggplot2::scale_fill_manual(values = QC_COLOURS, name = "QC", labels = stringr::str_to_sentence) +
    ggplot2::scale_x_continuous(breaks = scales::breaks_extended(n = 4)) +
    ggplot2::scale_y_continuous(labels = scales::label_comma(), breaks = int_breaks, expand = ggplot2::expansion(c(0, 0.05))) +
    ggplot2::labs(x = NULL, y = "Genomes") + theme_amr() +
    ggplot2::theme(strip.placement = "outside", strip.text = ggplot2::element_text(size = 8, hjust = 0.5))
}

#' Figure: candidates per source x tier (A), QC fail reasons (B), completeness vs contamination (C),
#' length and GC distributions (D); absent panels are dropped
#' @param cand candidates; @param qc qc summary; @param thr list(min_completeness, max_contamination)
#' @return patchwork or NULL (skip)
plot_qc_overview <- function(cand, qc, thr = list(min_completeness = 90, max_contamination = 5)) {
  p <- combine_panels(list(plot_candidates(cand), plot_fail_reasons(qc),
                           plot_completeness_contamination(qc, thr$min_completeness, thr$max_contamination),
                           plot_length_gc(qc)), ncol = 2)
  if (is.null(p)) return(skip_figure("qc_overview", "no candidates or QC table"))
  p
}
