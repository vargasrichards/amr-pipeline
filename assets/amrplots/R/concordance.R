# concordance.R - RGI vs AMRFinderPlus agreement: class-level kappa and gene-level discordance.
# The report reads compare/class_concordance.tsv and compare/gene_concordance.tsv; when they are absent,
# the same tables are computed here from the presence matrices / hit tables (CONTRACT columns).

CALL_COLOURS <- c(Both = "grey35", `RGI only` = unname(SOURCE_COLOURS["RGI"]),
                  `AMRFinderPlus only` = unname(SOURCE_COLOURS["AMRFinderPlus"]))

#' 2x2 agreement counts and kappa for every column shared by two 0/1 matrices on their common samples
#' @param a,b presence matrices (sample + 0/1 columns) of RGI (a) and AMRFinderPlus (b)
#' @param key name of the feature column in the output
#' @return tibble <key>, n_both, n_rgi_only, n_amrfinder_only, n_neither, n_genomes, agreement_pct, kappa
concordance_counts <- function(a, b, key) {
  s <- intersect(a$sample, b$sample)
  feats <- union(setdiff(names(a), "sample"), setdiff(names(b), "sample"))
  col_of <- function(m, f) { v <- m[[f]][match(s, m$sample)]; if (is.null(v)) rep(0L, length(s)) else v > 0 }
  out <- purrr::map_dfr(feats, function(f) {
    x <- col_of(a, f); y <- col_of(b, f)
    tibble::tibble(feature = f, n_both = sum(x & y), n_rgi_only = sum(x & !y), n_amrfinder_only = sum(!x & y),
                   n_neither = sum(!x & !y), n_genomes = length(s))
  })
  out <- dplyr::mutate(out, agreement_pct = 100 * (n_both + n_neither) / n_genomes,
                       kappa = cohen_kappa(n_both, n_rgi_only, n_amrfinder_only, n_neither))
  names(out)[1] <- key
  out
}

#' Class concordance (CONTRACT compare/class_concordance.tsv) from the two class presence matrices
#' @param cps named list of class presence matrices with RGI and AMRFinderPlus
#' @return tibble or NULL when either tool is missing
class_concordance_from_presence <- function(cps) {
  if (!all(TOOLS %in% names(cps))) return(NULL)
  concordance_counts(cps$RGI, cps$AMRFinderPlus, "drug_class")
}

#' Gene concordance (CONTRACT compare/gene_concordance.tsv) from the two hit tables via gene_key
#' @param hits named list of passing hit tables with RGI and AMRFinderPlus
#' @param universe samples analysed by both tools
#' @return tibble gene_key, rgi_names, amrfinder_names, n_both, n_rgi_only, n_amrfinder_only, n_neither, kappa
gene_concordance_from_hits <- function(hits, universe) {
  if (!all(TOOLS %in% names(hits))) return(NULL)
  wide <- function(h) h %>% dplyr::filter(sample %in% universe) %>% dplyr::distinct(sample, gene_key) %>%
    dplyr::mutate(v = 1L) %>% tidyr::pivot_wider(names_from = gene_key, values_from = v, values_fill = 0L) %>%
    dplyr::right_join(tibble::tibble(sample = universe), by = "sample") %>%
    dplyr::mutate(dplyr::across(-sample, ~ tidyr::replace_na(.x, 0L)))
  cc <- concordance_counts(wide(hits$RGI), wide(hits$AMRFinderPlus), "gene_key")
  nm <- function(h) h %>% dplyr::distinct(gene_key, gene) %>% dplyr::group_by(gene_key) %>%
    dplyr::summarise(names = paste(sort(unique(gene)), collapse = ";"), .groups = "drop")
  cc %>% dplyr::left_join(dplyr::rename(nm(hits$RGI), rgi_names = names), by = "gene_key") %>%
    dplyr::left_join(dplyr::rename(nm(hits$AMRFinderPlus), amrfinder_names = names), by = "gene_key") %>%
    dplyr::select(gene_key, rgi_names, amrfinder_names, n_both, n_rgi_only, n_amrfinder_only, n_neither, kappa)
}

#' Long table of call categories (Both / RGI only / AMRFinderPlus only) as % of genomes
#' @param cc concordance table with n_both, n_rgi_only, n_amrfinder_only, n_neither
#' @param key feature column
concordance_long <- function(cc, key) {
  n <- cc$n_both + cc$n_rgi_only + cc$n_amrfinder_only + cc$n_neither
  cc %>% dplyr::mutate(n_tot = n) %>%
    dplyr::select(dplyr::all_of(key), n_tot, Both = n_both, `RGI only` = n_rgi_only, `AMRFinderPlus only` = n_amrfinder_only) %>%
    tidyr::pivot_longer(c(Both, `RGI only`, `AMRFinderPlus only`), names_to = "call", values_to = "k") %>%
    dplyr::mutate(pct = 100 * k / n_tot, call = factor(call, rev(names(CALL_COLOURS))))
}

#' Panels: class-level call composition (% genomes) and Cohen's kappa
#' @param cc class concordance table
#' @return list of two ggplots, or NULL (skip)
class_concordance_panels <- function(cc) {
  if (!has_rows(cc)) return(skip_figure("concordance", "class concordance table absent (needs both tools)"))
  cc <- cc %>% dplyr::filter(n_both + n_rgi_only + n_amrfinder_only > 0, drug_class != "other") %>%
    dplyr::mutate(drug_class = stringr::str_to_sentence(drug_class))
  if (!nrow(cc)) return(skip_figure("concordance", "no class called by either tool"))
  ord <- cc %>% dplyr::arrange(n_both + n_rgi_only + n_amrfinder_only) %>% dplyr::pull(drug_class)
  long <- concordance_long(cc, "drug_class") %>% dplyr::mutate(drug_class = factor(drug_class, ord))
  pA <- ggplot2::ggplot(long, ggplot2::aes(pct, drug_class, fill = call)) +
    ggplot2::geom_col(width = 0.75) +
    ggplot2::scale_fill_manual(values = CALL_COLOURS, breaks = names(CALL_COLOURS), name = NULL) +
    ggplot2::scale_x_continuous(limits = c(0, 100), expand = ggplot2::expansion(c(0, 0.02))) +
    ggplot2::labs(x = "Genomes (%)", y = NULL) + theme_amr() +
    ggplot2::theme(legend.position = "top", legend.justification = "left")
  kd <- cc %>% dplyr::mutate(drug_class = factor(drug_class, ord))
  pB <- ggplot2::ggplot(kd, ggplot2::aes(kappa, drug_class)) +
    ggplot2::geom_vline(xintercept = c(0, 0.6), linewidth = 0.25, colour = "grey60", linetype = c("solid", "dashed")) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = kappa, yend = drug_class), linewidth = 0.4, colour = "grey30", na.rm = TRUE) +
    ggplot2::geom_point(size = 1.4, colour = "black", na.rm = TRUE) +
    ggplot2::scale_x_continuous(limits = c(min(-0.1, kd$kappa, na.rm = TRUE), 1), breaks = seq(-0.2, 1, 0.2)) +
    ggplot2::labs(x = "Cohen's kappa", y = NULL) + theme_amr() +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
  list(pA, pB)
}

#' Compact label for a ;-separated list of tool names sharing one gene_key: shortest name, "+N" for the rest
#' @param x character vector of ;-separated names
compact_names <- function(x) {
  vapply(strsplit(x, ";", fixed = TRUE), function(n) {
    s <- shorten(n[which.min(nchar(n))], 30)
    if (length(n) > 1) sprintf("%s +%d", s, length(n) - 1) else s
  }, "")
}

#' Panel: genes with the most discordant calls (counts of genomes per call category)
#' @param gc gene concordance table; @param top_n genes shown
#' @return ggplot or NULL (skip)
gene_discordance_panel <- function(gc, top_n = 20) {
  if (!has_rows(gc)) return(skip_figure("concordance (genes)", "gene concordance table absent"))
  gc <- gc %>% dplyr::mutate(n_disc = n_rgi_only + n_amrfinder_only) %>% dplyr::filter(n_disc > 0) %>%
    dplyr::slice_max(n_disc, n = top_n, with_ties = FALSE)
  if (!nrow(gc)) return(skip_figure("concordance (genes)", "no discordant gene calls"))
  gc <- gc %>% dplyr::mutate(label = make.unique(compact_names(dplyr::coalesce(amrfinder_names, rgi_names, gene_key)), sep = " "))
  long <- concordance_long(gc, "label") %>% dplyr::mutate(label = factor(label, rev(gc$label)))
  ggplot2::ggplot(long, ggplot2::aes(k, label, fill = call)) +
    ggplot2::geom_col(width = 0.75) +
    ggplot2::scale_fill_manual(values = CALL_COLOURS, breaks = names(CALL_COLOURS), name = NULL, guide = "none") +
    ggplot2::scale_x_continuous(labels = scales::label_comma(), expand = ggplot2::expansion(c(0, 0.03))) +
    ggplot2::labs(x = "Genomes", y = NULL) + theme_amr() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(face = "italic"))
}

#' Figure: class composition (A), class kappa (B) and gene-level discordance (C)
#' @param cc class concordance; @param gc gene concordance; @param top_n genes in panel C
#' @return patchwork or NULL (skip)
plot_concordance <- function(cc, gc, top_n = 20) {
  cl <- class_concordance_panels(cc)
  gp <- gene_discordance_panel(gc, top_n)
  if (is.null(cl) && is.null(gp)) return(NULL)
  top <- if (!is.null(cl)) patchwork::wrap_plots(cl, ncol = 2, widths = c(2.2, 1)) else NULL
  if (is.null(gp)) return(tag_panels(top))
  if (is.null(top)) return(tag_panels(patchwork::wrap_plots(list(gp))))
  tag_panels(patchwork::wrap_plots(list(cl[[1]], cl[[2]], gp), design = "AB\nCC", widths = c(2.2, 1),
                                   heights = c(1, 1.1)))
}
