# mge_clusters.R - MGE clusters (vclust plasmid PTUs / MIUViG vOTUs) and length-bin analysis
# Inputs: mge_clusters/{mge_clusters,mge_cluster_summary,mge_length_bins}.tsv (docs/CONTRACT.md), optional
# genomad_genome_summary (denominator) and PopPUNK sample_lineages.

GROUP_COLOURS <- c(plasmid = unname(MGE_COLOURS["plasmid"]), virus = unname(MGE_COLOURS["provirus"]))

#' Read mge_clusters.tsv (one row per element)
read_mge_clusters <- function(path) {
  x <- read_tsv_chr(path)
  if (is.null(x)) return(NULL)
  num_cols(x, c("length", "cluster_size", "cluster_genomes"))
}

#' Read mge_cluster_summary.tsv (one row per cluster)
read_mge_cluster_summary <- function(path) {
  x <- read_tsv_chr(path)
  if (is.null(x)) return(NULL)
  num_cols(x, c("n_elements", "n_genomes", "pct_genomes", "representative_length", "median_length", "min_length",
                "max_length", "n_elements_amr", "pct_elements_amr", "n_conjugative"))
}

#' Read mge_length_bins.tsv (one row per element class x length bin)
read_mge_length_bins <- function(path) {
  x <- read_tsv_chr(path)
  if (is.null(x)) return(NULL)
  num_cols(x, c("bin_min", "bin_max", "n_elements", "n_genomes", "pct_genomes", "median_length", "n_clusters",
                "n_singleton_clusters", "n_elements_amr", "pct_elements_amr", "n_conjugative"))
}

#' Length-bin labels in size order
bin_levels <- function(bins) unique(bins$length_bin[order(bins$bin_min)])

#' Length-bin figure: A length distribution per class (bin edges dashed); B % of elements carrying an AMR gene per
#' bin (Wilson 95%); C clusters per bin, multi-genome vs singleton
#' @param bins mge_length_bins; @param mc mge_clusters (element lengths)
plot_mge_length_bins <- function(bins, mc) {
  if (!has_rows(bins) || sum(bins$n_elements, na.rm = TRUE) == 0)
    return(skip_figure("mge_length_bins", "no mge_clusters/mge_length_bins.tsv or no elements"))
  lv <- bin_levels(bins)
  b <- bins %>% dplyr::filter(n_elements > 0) %>%
    dplyr::mutate(length_bin = factor(length_bin, levels = lv), element_class = factor(element_class, levels = names(MGE_COLOURS)))
  pA <- NULL
  if (has_rows(mc) && any(!is.na(mc$length))) {
    edges <- sort(unique(bins$bin_min[bins$bin_min > 0]))
    pA <- ggplot2::ggplot(dplyr::filter(mc, !is.na(length), length > 0),
                          ggplot2::aes(length / 1000, fill = element_class)) +
      ggplot2::geom_histogram(bins = 40, colour = NA) +
      ggplot2::geom_vline(xintercept = edges / 1000, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
      ggplot2::scale_x_log10(labels = scales::label_number(accuracy = 1)) +
      ggplot2::scale_fill_manual(values = MGE_COLOURS, drop = TRUE, name = NULL) +
      ggplot2::facet_wrap(~element_class, ncol = 1, scales = "free_y") +
      ggplot2::labs(x = "Element length (kb, log scale; dashed = bin edges)", y = "Elements") +
      theme_amr() + ggplot2::theme(legend.position = "none")
  }
  ci <- dplyr::bind_cols(b, wilson_ci(b$n_elements_amr, b$n_elements))
  pB <- ggplot2::ggplot(ci, ggplot2::aes(length_bin, pct, colour = element_class)) +
    ggplot2::geom_pointrange(ggplot2::aes(ymin = lo, ymax = hi), position = ggplot2::position_dodge(width = 0.5),
                             size = 0.25) +
    ggplot2::geom_text(ggplot2::aes(y = hi, label = n_elements), position = ggplot2::position_dodge(width = 0.5),
                       vjust = -0.4, size = 2, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = MGE_COLOURS, drop = TRUE, name = NULL) +
    ggplot2::scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 25)) +
    ggplot2::labs(x = NULL, y = "% elements with an AMR gene\n(label: elements)") +
    theme_amr() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1), legend.position = "top")
  pC <- NULL
  cc <- dplyr::filter(b, !is.na(n_clusters), n_clusters > 0)
  if (has_rows(cc)) {
    long <- dplyr::bind_rows(
      dplyr::transmute(cc, element_class, length_bin, kind = "shared (>= 2 elements)", n = n_clusters - n_singleton_clusters),
      dplyr::transmute(cc, element_class, length_bin, kind = "singleton", n = n_singleton_clusters))
    pC <- ggplot2::ggplot(long, ggplot2::aes(length_bin, n, fill = kind)) +
      ggplot2::geom_col(width = 0.7) +
      ggplot2::facet_wrap(~element_class, nrow = 1, scales = "free_y") +
      ggplot2::scale_fill_manual(values = c(`shared (>= 2 elements)` = "grey30", singleton = "grey75"), name = NULL) +
      ggplot2::scale_y_continuous(breaks = int_breaks) +
      ggplot2::labs(x = "Length bin", y = "Clusters (PTU / vOTU)") +
      theme_amr() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1), legend.position = "top")
  }
  if (is.null(pA)) return(combine_panels(list(pB, pC), ncol = 1))
  combine_panels(list(pA, pB, pC), design = "AB\nAC", widths = c(1, 1.4))
}

#' Cluster x lineage carriage: % of each lineage's genomes carrying each cluster
#' @param mc mge_clusters; @param lin read_sample_lineages(); @param universe genomes analysed by geNomad
#' @param clusters cluster ids to keep (rows); @param top_lineages largest lineages kept
cluster_lineage_carriage <- function(mc, lin, universe, clusters, top_lineages = 15) {
  if (!has_rows(lin) || !has_rows(mc)) return(NULL)
  l <- dplyr::filter(lin, sample %in% universe, !is.na(lineage))
  if (!has_rows(l)) return(NULL)
  sizes <- dplyr::count(l, lineage, name = "n_lineage") %>% dplyr::slice_max(n_lineage, n = top_lineages, with_ties = FALSE)
  carry <- mc %>% dplyr::filter(cluster %in% clusters) %>% dplyr::distinct(sample, cluster) %>%
    dplyr::inner_join(dplyr::select(l, sample, lineage), by = "sample") %>%
    dplyr::count(cluster, lineage, name = "n_carrying")
  tidyr::expand_grid(cluster = clusters, lineage = sizes$lineage) %>%
    dplyr::left_join(sizes, by = "lineage") %>%
    dplyr::left_join(carry, by = c("cluster", "lineage")) %>%
    dplyr::mutate(n_carrying = dplyr::coalesce(n_carrying, 0L), pct = 100 * n_carrying / n_lineage)
}

#' Cluster figure: A most prevalent clusters (% of genomes; label = representative length and top AMR genes);
#' B with PopPUNK lineages, % of each large lineage's genomes carrying each of those clusters
#' @param cs mge_cluster_summary; @param mc mge_clusters; @param lin sample lineages; @param gs genomad summary
#' @param top_clusters clusters shown
plot_mge_clusters <- function(cs, mc, lin = NULL, gs = NULL, top_clusters = 25, top_lineages = 15) {
  if (!has_rows(cs)) return(skip_figure("mge_clusters", "no mge_clusters/mge_cluster_summary.tsv (run_mge_clusters)"))
  top <- cs %>% dplyr::filter(n_genomes >= 2) %>% dplyr::arrange(dplyr::desc(n_genomes), cluster) %>%
    utils::head(top_clusters)
  if (!has_rows(top)) return(skip_figure("mge_clusters", "no cluster is shared by >= 2 genomes"))
  genes3 <- vapply(strsplit(dplyr::coalesce(top$amr_genes, ""), ";"), function(g) {
    g <- sub(":[0-9]+$", "", g[nzchar(g)])
    if (!length(g)) "" else paste(utils::head(g, 3), collapse = ", ")
  }, "")
  top <- top %>% dplyr::mutate(
    label = sprintf("%s kb%s", formatC(representative_length / 1000, format = "fg", digits = 3),
                    ifelse(nzchar(genes3), paste0(" | ", genes3), "")),
    cluster = factor(cluster, levels = rev(cluster)))
  pA <- ggplot2::ggplot(top, ggplot2::aes(pct_genomes, cluster, fill = group)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = label), hjust = -0.05, size = 2) +
    ggplot2::scale_fill_manual(values = GROUP_COLOURS, name = NULL,
                               labels = c(plasmid = "plasmid (PTU)", virus = "virus / provirus (vOTU)")) +
    ggplot2::scale_x_continuous(limits = c(0, min(100, max(top$pct_genomes) * 1.6 + 5)),
                                expand = ggplot2::expansion(mult = c(0, 0.02))) +
    ggplot2::labs(x = "% of genomes carrying the cluster", y = NULL) +
    theme_amr() + ggplot2::theme(legend.position = "top")
  universe <- if (has_rows(gs)) gs$sample[is.na(gs$status) | gs$status == "ok"] else unique(mc$sample)
  hm <- cluster_lineage_carriage(mc, lin, universe, as.character(top$cluster), top_lineages)
  if (!has_rows(hm)) return(combine_panels(list(pA)))
  ord <- hm %>% dplyr::distinct(lineage, n_lineage) %>% dplyr::arrange(dplyr::desc(n_lineage))
  hm <- hm %>% dplyr::mutate(cluster = factor(cluster, levels = levels(top$cluster)),
                             lineage = factor(sprintf("%s (%d)", lineage, n_lineage),
                                              levels = sprintf("%s (%d)", ord$lineage, ord$n_lineage)))
  pB <- ggplot2::ggplot(hm, ggplot2::aes(lineage, cluster, fill = pct)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.2) +
    ggplot2::scale_fill_gradient(low = "grey96", high = "#08306b", limits = c(0, 100), breaks = c(0, 50, 100), name = "% of lineage") +
    ggplot2::labs(x = "PopPUNK lineage (genomes)", y = NULL) +
    theme_amr() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                                 axis.text.y = ggplot2::element_blank(), legend.position = "top")
  combine_panels(list(pA, pB), ncol = 2, widths = c(1.2, 1))
}
