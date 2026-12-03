# amr.R - AMR class and gene prevalence per tool (Wilson 95% intervals) and multidrug distribution.

#' Classes merged when counting resistance classes per genome (subclass -> class); NA = not counted
CLASS_GROUPS <- c(carbapenem = "beta-lactam", cephalosporin = "beta-lactam", lincosamide = "MLS",
                  macrolide = "MLS", streptogramin = "MLS", other = NA, `efflux-multidrug` = NA)

#' Prevalence of every column of 0/1 presence matrices, per tool
#' @param mats named list (tool -> presence matrix with `sample` + 0/1 columns)
#' @param what name of the feature column in the output ("drug_class" or "gene")
#' @return tibble tool, <what>, k, n, pct, lo, hi
matrix_prevalence <- function(mats, what) {
  out <- purrr::imap_dfr(mats, function(m, tool) {
    cols <- setdiff(names(m), "sample")
    if (!length(cols) || !nrow(m)) return(NULL)
    tibble::tibble(tool = tool, feature = cols, k = colSums(m[cols]), n = nrow(m))
  })
  if (!has_rows(out)) return(NULL)
  out <- dplyr::bind_cols(out, wilson_ci(out$k, out$n))
  names(out)[names(out) == "feature"] <- what
  out
}

#' Drug-class prevalence per tool from the *_class_presence.tsv matrices
#' @param cps named list of class presence matrices
class_prevalence <- function(cps) matrix_prevalence(cps, "drug_class")

#' Gene prevalence per tool from the *_presence.tsv matrices, top `top_n` genes per tool
#' @param pms named list of gene presence matrices; @param top_n genes kept per tool
gene_prevalence <- function(pms, top_n = 30) {
  g <- matrix_prevalence(pms, "gene")
  if (is.null(g)) return(NULL)
  g %>% dplyr::filter(k > 0) %>% dplyr::group_by(tool) %>% dplyr::slice_max(k, n = top_n, with_ties = FALSE) %>%
    dplyr::ungroup()
}

#' Number of resistance classes per genome (subclasses merged, MLS counted once, other/efflux excluded)
#' @param cp class presence matrix (sample + 0/1 class columns)
#' @return tibble sample, n_classes, multidrug (n_classes >= 3)
count_classes <- function(cp) {
  long <- tidyr::pivot_longer(cp, -sample, names_to = "drug_class", values_to = "present") %>%
    dplyr::filter(present > 0) %>%
    dplyr::mutate(group = ifelse(drug_class %in% names(CLASS_GROUPS), CLASS_GROUPS[drug_class], drug_class)) %>%
    dplyr::filter(!is.na(group))
  n <- long %>% dplyr::distinct(sample, group) %>% dplyr::count(sample, name = "n_classes")
  tibble::tibble(sample = cp$sample) %>% dplyr::left_join(n, by = "sample") %>%
    dplyr::mutate(n_classes = tidyr::replace_na(n_classes, 0L), multidrug = n_classes >= 3)
}

#' Distribution of the number of resistance classes per genome, per tool
#' @param cps named list of class presence matrices
#' @return tibble tool, n_classes, k, n, pct, lo, hi
multidrug_distribution <- function(cps) {
  out <- purrr::imap_dfr(cps, function(cp, tool) {
    cc <- count_classes(cp)
    cc %>% dplyr::count(n_classes, name = "k") %>% dplyr::mutate(tool = tool, n = nrow(cc))
  })
  if (!has_rows(out)) return(NULL)
  dplyr::bind_cols(out, wilson_ci(out$k, out$n)) %>% dplyr::relocate(tool)
}

#' Point-range plot of prevalence (Wilson 95%) per feature, tools dodged
#' @param prev tibble with tool, a feature column, pct, lo, hi
#' @param feature name of the feature column
#' @param ylab axis title for the features (NULL for none)
#' @param italic italic feature labels (gene names)
#' @return ggplot
prevalence_pointrange <- function(prev, feature, ylab = NULL, italic = FALSE) {
  ord <- prev %>% dplyr::group_by(.data[[feature]]) %>% dplyr::summarise(m = max(pct), .groups = "drop") %>%
    dplyr::arrange(m) %>% dplyr::pull(1)
  d <- prev %>% dplyr::mutate(f = factor(.data[[feature]], ord), tool = factor(tool, rev(TOOLS)))
  ggplot2::ggplot(d, ggplot2::aes(pct, f, colour = tool)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.4,
                           position = ggplot2::position_dodge(width = 0.6), orientation = "y") +
    ggplot2::geom_point(size = 1.1, position = ggplot2::position_dodge(width = 0.6)) +
    ggplot2::scale_colour_manual(values = SOURCE_COLOURS, breaks = TOOLS, name = NULL) +
    ggplot2::scale_x_continuous(limits = c(0, 100), expand = ggplot2::expansion(c(0, 0.02))) +
    ggplot2::labs(x = "Genomes (%)", y = ylab) + theme_amr() +
    ggplot2::theme(legend.position = "top", legend.justification = "left",
                   axis.text.y = ggplot2::element_text(face = if (italic) "italic" else "plain"))
}

#' Figure: drug-class prevalence per tool
#' @param prev class_prevalence() output
#' @return ggplot or NULL (skip)
plot_class_prevalence <- function(prev) {
  if (!has_rows(prev)) return(skip_figure("amr_classes", "no class presence matrix"))
  # classes absent in every tool carry no information; the full table stays in report/tables/class_prevalence.tsv
  found <- prev %>% dplyr::group_by(drug_class) %>% dplyr::summarise(k = sum(k), .groups = "drop") %>%
    dplyr::filter(k > 0) %>% dplyr::pull(drug_class)
  if (!length(found)) return(skip_figure("amr_classes", "no drug class detected by any tool"))
  prev <- prev %>% dplyr::filter(drug_class %in% found) %>% dplyr::mutate(drug_class = stringr::str_to_sentence(drug_class))
  prevalence_pointrange(prev, "drug_class")
}

#' Figure: prevalence of the most common genes per tool (faceted by tool)
#' @param prev gene_prevalence() output
#' @return ggplot or NULL (skip)
plot_gene_prevalence <- function(prev) {
  if (!has_rows(prev)) return(skip_figure("amr_genes", "no gene presence matrix with hits"))
  d <- prev %>% dplyr::mutate(label = shorten(gene, 36), key = paste(tool, label, sep = "\r"))
  ord <- d %>% dplyr::arrange(tool, pct) %>% dplyr::pull(key)
  d <- d %>% dplyr::mutate(key = factor(key, ord), tool = factor(tool, TOOLS))
  ggplot2::ggplot(d, ggplot2::aes(pct, key, colour = tool)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.4, orientation = "y") +
    ggplot2::geom_point(size = 1.1) +
    ggplot2::facet_wrap(~ tool, scales = "free_y") +
    ggplot2::scale_y_discrete(labels = function(x) sub("^.*\r", "", x)) +
    ggplot2::scale_colour_manual(values = SOURCE_COLOURS, guide = "none") +
    ggplot2::scale_x_continuous(limits = c(0, 100), expand = ggplot2::expansion(c(0, 0.02))) +
    ggplot2::labs(x = "Genomes (%)", y = NULL) + theme_amr() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(face = "italic"))
}

#' Figure panel: % of genomes by number of resistance classes, per tool (Wilson 95%)
#' @param md multidrug_distribution() output
#' @return ggplot or NULL (skip)
plot_multidrug <- function(md) {
  if (!has_rows(md)) return(skip_figure("amr_multidrug", "no class presence matrix"))
  d <- md %>% tidyr::complete(tool, n_classes = 0:max(md$n_classes), fill = list(pct = 0, lo = NA_real_, hi = NA_real_)) %>%
    dplyr::mutate(tool = factor(tool, TOOLS))
  ggplot2::ggplot(d, ggplot2::aes(n_classes, pct, fill = tool)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.85, preserve = "single"), width = 0.8) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = hi), position = ggplot2::position_dodge(width = 0.85, preserve = "single"),
                           width = 0.25, linewidth = 0.3, na.rm = TRUE) +
    ggplot2::scale_fill_manual(values = SOURCE_COLOURS, breaks = TOOLS, name = NULL) +
    ggplot2::scale_x_continuous(breaks = 0:max(d$n_classes)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(c(0, 0.05))) +
    ggplot2::labs(x = "Resistance classes per genome", y = "Genomes (%)") + theme_amr() +
    ggplot2::theme(legend.position = "top", legend.justification = "left")
}
