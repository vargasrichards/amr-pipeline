# mge_population.R - mobile genetic elements across ALL genomes (mge_replicons draws a few complete genomes only):
# carriage of each element class, where the most common AMR genes sit, and carriage by lineage.

#' Genomes analysed by geNomad (status ok), else every genome seen in the element / location tables
#' @param el elements; @param gs genome summary or NULL; @param loc AMR locations or NULL
mge_universe <- function(el, gs = NULL, loc = NULL) {
  if (has_rows(gs)) return(gs$sample[is.na(gs$status) | gs$status == "ok"])
  unique(c(if (has_rows(el)) el$sample, if (has_rows(loc)) loc$sample))
}

#' Tool whose AMR locations are summarised: AMRFinderPlus if present, else the first tool in the table
#' @param loc AMR locations
location_tool <- function(loc) {
  t <- unique(loc$tool[!is.na(loc$tool)])
  if (!length(t)) return(NA_character_)
  if ("AMRFinderPlus" %in% t) "AMRFinderPlus" else t[1]
}

#' Per-genome MGE and AMR-location flags
#' @param el elements; @param gs summary or NULL; @param loc AMR locations or NULL
#' @return tibble sample, plasmid, provirus, virus (logical: >= 1 element), amr_on_mge (>= 1 AMR gene on an
#'   element), n_amr_chromosome, n_amr_mge
mge_genome_flags <- function(el, gs = NULL, loc = NULL) {
  u <- mge_universe(el, gs, loc)
  if (!length(u)) return(NULL)
  out <- tibble::tibble(sample = u)
  for (k in MGE_CLASSES) {
    has <- if (has_rows(gs) && paste0("n_", k) %in% names(gs)) gs$sample[suppressWarnings(as.numeric(gs[[paste0("n_", k)]])) > 0]
           else if (has_rows(el)) unique(el$sample[el$element_class == k]) else character()
    out[[k]] <- out$sample %in% has
  }
  if (has_rows(loc)) {
    t <- location_tool(loc)
    l <- dplyr::filter(loc, sample %in% u, is.na(t) | tool == t)
    n <- l %>% dplyr::mutate(mge = location != "chromosome") %>% dplyr::group_by(sample) %>%
      dplyr::summarise(n_amr_mge = sum(mge), n_amr_chromosome = sum(!mge), .groups = "drop")
    out <- dplyr::left_join(out, n, by = "sample") %>%
      dplyr::mutate(dplyr::across(c(n_amr_mge, n_amr_chromosome), ~ tidyr::replace_na(.x, 0L)), amr_on_mge = n_amr_mge > 0)
  }
  out
}

#' Panel: % of genomes carrying >= 1 element of each class (Wilson 95%), plus % with an AMR gene on an element
#' @param flags mge_genome_flags() output
plot_mge_carriage <- function(flags) {
  if (!has_rows(flags)) return(NULL)
  cols <- intersect(c(MGE_CLASSES, "amr_on_mge"), names(flags))
  d <- purrr::map_dfr(cols, function(c) dplyr::bind_cols(tibble::tibble(what = c, k = sum(flags[[c]]), n = nrow(flags)),
                                                          wilson_ci(sum(flags[[c]]), nrow(flags))))
  labs <- c(plasmid = "Plasmid", provirus = "Provirus", virus = "Virus", amr_on_mge = "AMR gene on MGE")
  d <- dplyr::mutate(d, what = factor(what, rev(cols)))
  ggplot2::ggplot(d, ggplot2::aes(pct, what, colour = what)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lo, xmax = hi), width = 0.25, linewidth = 0.4, orientation = "y") +
    ggplot2::geom_point(size = 1.8) +
    ggplot2::scale_colour_manual(values = c(MGE_COLOURS, amr_on_mge = "black"), guide = "none") +
    ggplot2::scale_y_discrete(labels = labs) +
    ggplot2::scale_x_continuous(limits = c(0, 100), expand = ggplot2::expansion(c(0, 0.02))) +
    ggplot2::labs(x = sprintf("Genomes (%%, n = %s)", scales::comma(nrow(flags))), y = NULL) + theme_amr()
}

#' Location of the most common AMR genes across all genomes
#' @param loc AMR locations; @param universe genomes analysed by geNomad; @param top_n genes kept
#' @return tibble gene, location, copies, n_genomes (genomes carrying the gene), share (of the gene's copies)
amr_gene_locations <- function(loc, universe, top_n = 25) {
  if (!has_rows(loc)) return(NULL)
  t <- location_tool(loc)
  l <- dplyr::filter(loc, sample %in% universe, is.na(t) | tool == t)
  if (!nrow(l)) return(NULL)
  top <- l %>% dplyr::distinct(sample, gene) %>% dplyr::count(gene, name = "n_genomes", sort = TRUE) %>% utils::head(top_n)
  l %>% dplyr::filter(gene %in% top$gene) %>% dplyr::count(gene, location, name = "copies") %>%
    dplyr::group_by(gene) %>% dplyr::mutate(share = copies / sum(copies)) %>% dplyr::ungroup() %>%
    dplyr::left_join(top, by = "gene") %>% dplyr::mutate(tool = t)
}

#' Panel: share of each top AMR gene's copies by location (chromosome / plasmid / provirus / virus)
#' @param gl amr_gene_locations() output
plot_amr_gene_locations <- function(gl) {
  if (!has_rows(gl)) return(NULL)
  ord <- gl %>% dplyr::group_by(gene) %>% dplyr::summarise(mob = sum(share[location != "chromosome"]), n = n_genomes[1], .groups = "drop") %>%
    dplyr::arrange(mob, n)
  labs <- stats::setNames(sprintf("%s (%s)", ord$gene, scales::comma(ord$n)), ord$gene)
  d <- dplyr::mutate(gl, gene = factor(gene, ord$gene), location = factor(location, rev(LOCATIONS)))
  ggplot2::ggplot(d, ggplot2::aes(100 * share, gene, fill = location)) + ggplot2::geom_col(width = 0.75) +
    ggplot2::scale_fill_manual(values = MGE_COLOURS, breaks = LOCATIONS, labels = stringr::str_to_sentence, name = NULL) +
    ggplot2::scale_y_discrete(labels = labs) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(c(0, 0.01))) +
    ggplot2::labs(x = "Gene copies (%)", y = NULL) + theme_amr() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(face = "italic"), legend.position = "bottom",
                   legend.justification = "left")
}

#' Panel: % of genomes with a plasmid and with an AMR gene on an MGE, per top lineage (Wilson 95%)
#' @param flags mge_genome_flags() output; @param lin read_sample_lineages() output; @param top_n lineages
plot_mge_by_lineage <- function(flags, lin, top_n = 15) {
  if (!has_rows(flags) || !has_rows(lin)) return(NULL)
  f <- dplyr::inner_join(flags, dplyr::select(lin, sample, lineage), by = "sample") %>% dplyr::filter(!is.na(lineage))
  if (!nrow(f)) return(NULL)
  top <- f %>% dplyr::count(lineage, sort = TRUE) %>% utils::head(top_n)
  cols <- intersect(c("plasmid", "amr_on_mge"), names(f))
  d <- purrr::map_dfr(cols, function(c) prevalence_by(dplyr::filter(f, lineage %in% top$lineage), .data[[c]], lineage) %>%
                        dplyr::mutate(what = c))
  labs <- stats::setNames(sprintf("%s (%s)", top$lineage, scales::comma(top$n)), top$lineage)
  d <- dplyr::mutate(d, lineage = factor(lineage, rev(top$lineage)),
                     what = factor(what, cols, c(plasmid = "Plasmid", amr_on_mge = "AMR gene on MGE")[cols]))
  ggplot2::ggplot(d, ggplot2::aes(pct, lineage, colour = what)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.4, orientation = "y",
                           position = ggplot2::position_dodge(width = 0.6)) +
    ggplot2::geom_point(size = 1.4, position = ggplot2::position_dodge(width = 0.6)) +
    ggplot2::scale_colour_manual(values = c(Plasmid = MGE_COLOURS[["plasmid"]], `AMR gene on MGE` = "black"), name = NULL) +
    ggplot2::scale_y_discrete(labels = labs) +
    ggplot2::scale_x_continuous(limits = c(0, 100), expand = ggplot2::expansion(c(0, 0.02))) +
    ggplot2::labs(x = "Genomes (%)", y = NULL) + theme_amr() +
    ggplot2::theme(legend.position = "bottom", legend.justification = "left")
}

#' Figure: element carriage (A), carriage by lineage (B, with PopPUNK), AMR-gene locations across all genomes (C)
#' @param el elements; @param gs summary; @param loc AMR locations; @param lin lineages or NULL
#' @param top_genes genes in B; @param top_lineages lineages in C
#' @return patchwork or NULL (skip)
plot_mge_genomes <- function(el, gs, loc, lin = NULL, top_genes = 25, top_lineages = 15) {
  if (!has_rows(el) && !has_rows(gs)) return(skip_figure("mge_genomes", "no geNomad results"))
  flags <- mge_genome_flags(el, gs, loc)
  if (!has_rows(flags)) return(skip_figure("mge_genomes", "no genomes analysed by geNomad"))
  pA <- plot_mge_carriage(flags)
  pB <- plot_amr_gene_locations(amr_gene_locations(loc, flags$sample, top_genes))
  pC <- plot_mge_by_lineage(flags, lin, top_lineages)
  if (is.null(pB) && is.null(pC)) return(combine_panels(list(pA)))
  if (is.null(pC)) return(combine_panels(list(pA, pB), ncol = 2, widths = c(1, 1.3)))
  if (is.null(pB)) return(combine_panels(list(pA, pC), ncol = 2))
  combine_panels(list(pA, pC, pB), design = "AB\nCC", heights = c(1, 1.4))
}
