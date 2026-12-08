# mge.R - mobile genetic elements (geNomad) and AMR genes on them (genomad/*, mge_amr/amr_locations.tsv).

MGE_CLASSES <- c("plasmid", "provirus", "virus")
LOCATIONS <- c("chromosome", MGE_CLASSES)

#' Elements per genome by class, including genomes with none
#' @param el read_genomad_elements() output
#' @param gs genomad_genome_summary table (sample, n_plasmid, n_provirus, n_virus, status) or NULL
#' @return tibble sample, element_class, n
elements_per_genome <- function(el, gs = NULL) {
  if (has_rows(gs)) {
    gs %>% dplyr::filter(is.na(status) | status == "ok") %>%
      dplyr::transmute(sample, plasmid = as.numeric(n_plasmid), provirus = as.numeric(n_provirus),
                       virus = as.numeric(n_virus)) %>%
      tidyr::pivot_longer(-sample, names_to = "element_class", values_to = "n")
  } else {
    el %>% dplyr::count(sample, element_class) %>%
      tidyr::complete(sample, element_class = MGE_CLASSES, fill = list(n = 0))
  }
}

#' Panel: distribution of elements per genome, one facet per element class
#' @param epg elements_per_genome() output
#' @return ggplot or NULL (skip)
plot_elements_per_genome <- function(epg) {
  if (!has_rows(epg)) return(skip_figure("mge_overview (elements)", "no geNomad results"))
  d <- epg %>% dplyr::count(element_class, n, name = "genomes") %>%
    dplyr::mutate(element_class = factor(stringr::str_to_sentence(element_class), stringr::str_to_sentence(MGE_CLASSES)))
  ggplot2::ggplot(d, ggplot2::aes(n, genomes, fill = element_class)) + ggplot2::geom_col(width = 0.8) +
    ggplot2::facet_wrap(~ element_class, nrow = 1, scales = "free_x") +
    ggplot2::scale_fill_manual(values = stats::setNames(MGE_COLOURS[MGE_CLASSES], stringr::str_to_sentence(MGE_CLASSES)), guide = "none") +
    ggplot2::scale_x_continuous(breaks = function(l) unique(floor(pretty(l)))) +
    ggplot2::scale_y_continuous(labels = scales::label_comma(), breaks = int_breaks,
                                expand = ggplot2::expansion(c(0, 0.05))) +
    ggplot2::labs(x = "Elements per genome", y = "Genomes") + theme_amr()
}

#' Panel: plasmid size distribution (log10 kb); individual plasmids are drawn as a rug
#' @param el read_genomad_elements() output
#' @return ggplot or NULL (skip)
plot_plasmid_sizes <- function(el) {
  d <- if (has_rows(el)) dplyr::filter(el, element_class == "plasmid", !is.na(length)) else NULL
  if (!has_rows(d)) return(skip_figure("mge_overview (plasmid sizes)", "no plasmids"))
  ggplot2::ggplot(d, ggplot2::aes(length / 1e3)) +
    ggplot2::geom_histogram(bins = min(30, max(5, nrow(d))), fill = MGE_COLOURS[["plasmid"]], colour = NA) +
    ggplot2::geom_rug(linewidth = 0.2, length = grid::unit(3, "pt"), colour = "black") +
    ggplot2::scale_x_log10(labels = scales::label_comma()) +
    ggplot2::scale_y_continuous(breaks = int_breaks, expand = ggplot2::expansion(c(0, 0.05))) +
    ggplot2::labs(x = "Plasmid length (kb)", y = "Plasmids") + theme_amr()
}

#' Panel: AMR genes by drug class and location (chromosome / plasmid / provirus / virus)
#' @param loc read_amr_locations() output
#' @param tool tool whose hits are counted (amr_locations may hold both)
#' @return ggplot or NULL (skip)
plot_amr_locations <- function(loc, tool = "AMRFinderPlus") {
  d <- if (has_rows(loc)) dplyr::filter(loc, .data$tool == !!tool | is.na(.data$tool)) else NULL
  if (!has_rows(d)) return(skip_figure("mge_overview (AMR locations)", "mge_amr/amr_locations.tsv absent"))
  d <- d %>% tidyr::separate_rows(drug_class, sep = ";") %>%
    dplyr::mutate(drug_class = stringr::str_to_sentence(tidyr::replace_na(drug_class, "other"))) %>%
    dplyr::count(drug_class, location)
  ord <- d %>% dplyr::group_by(drug_class) %>% dplyr::summarise(n = sum(n)) %>% dplyr::arrange(n) %>% dplyr::pull(drug_class)
  d <- dplyr::mutate(d, drug_class = factor(drug_class, ord),
                     location = factor(location, rev(LOCATIONS)))
  ggplot2::ggplot(d, ggplot2::aes(n, drug_class, fill = location)) + ggplot2::geom_col(width = 0.75) +
    ggplot2::scale_fill_manual(values = MGE_COLOURS, breaks = LOCATIONS, labels = stringr::str_to_sentence,
                               name = "Location") +
    ggplot2::scale_x_continuous(labels = scales::label_comma(), breaks = int_breaks, expand = ggplot2::expansion(c(0, 0.05))) +
    ggplot2::labs(x = "AMR genes", y = NULL) + theme_amr()
}

#' Figure: elements per genome (A), plasmid sizes (B), AMR genes by location (C)
#' @param el elements; @param gs genome summary (or NULL); @param loc AMR locations
#' @return patchwork or NULL (skip)
plot_mge_overview <- function(el, gs, loc) {
  epg <- if (has_rows(el) || has_rows(gs)) elements_per_genome(el, gs) else NULL
  p <- combine_panels(list(plot_elements_per_genome(epg), plot_plasmid_sizes(el), plot_amr_locations(loc)),
                      design = "AA\nBC", widths = c(1, 1.3))
  if (is.null(p)) return(skip_figure("mge_overview", "no geNomad or AMR-location table"))
  p
}

#' Genomes to draw as replicon tracks: assemblies whose chromosome is one sequence
#'
#' A genome qualifies when NCBI calls it Complete Genome / Chromosome (metadata), or when every contig except one
#' is a whole-contig geNomad element (qc_summary n_contigs), so gene coordinates on the chromosome track are
#' unambiguous. Draft genomes cannot be drawn this way; plot_mge_genomes() summarises every genome instead.
#' Genomes with AMR genes on mobile elements come first, then those with most elements.
#' @param el elements; @param meta metadata (ncbi_assembly_level) or NULL; @param qc QC summary or NULL
#' @param max_genomes cap; @param loc AMR locations or NULL
#' @return character vector of samples
complete_genomes <- function(el, meta, qc, max_genomes = 6, loc = NULL) {
  cand <- character()
  if (has_rows(meta) && "ncbi_assembly_level" %in% names(meta))
    cand <- meta$sample[meta$ncbi_assembly_level %in% c("Complete Genome", "Chromosome")]
  if (has_rows(qc)) {
    whole <- el %>% dplyr::filter(element_class != "provirus") %>% dplyr::distinct(sample, contig) %>% dplyr::count(sample, name = "n_mge")
    q <- dplyr::left_join(dplyr::select(qc, sample, n_contigs), whole, by = "sample") %>%
      dplyr::mutate(n_mge = tidyr::replace_na(n_mge, 0L))
    cand <- union(cand, q$sample[!is.na(q$n_contigs) & q$n_contigs - q$n_mge == 1])
  }
  cand <- intersect(unique(el$sample), cand)
  if (!length(cand)) return(character())
  mob <- if (has_rows(loc)) loc %>% dplyr::filter(location != "chromosome") %>% dplyr::count(sample, name = "n_amr_mge") else
    tibble::tibble(sample = character(), n_amr_mge = integer())
  el %>% dplyr::filter(sample %in% cand) %>% dplyr::count(sample, name = "n_el") %>%
    dplyr::left_join(mob, by = "sample") %>% dplyr::mutate(n_amr_mge = tidyr::replace_na(n_amr_mge, 0L)) %>%
    dplyr::arrange(dplyr::desc(n_amr_mge > 0), dplyr::desc(n_el), sample) %>%
    utils::head(max_genomes) %>% dplyr::pull(sample)
}

#' Tracks of the chromosome(s) and MGE contigs of complete genomes
#'
#' Chromosome length = assembly length (qc_summary) minus whole-contig elements, or the largest observed
#' coordinate when the QC table is absent (geNomad does not report non-MGE contig lengths).
#' @param el elements; @param loc AMR locations (or NULL); @param qc QC summary (or NULL); @param samples genomes
#' @return list(chrom = tibble, contigs = tibble, pro = tibble, genes = tibble)
replicon_layout <- function(el, loc, qc, samples) {
  el <- dplyr::filter(el, sample %in% samples)
  whole <- el %>% dplyr::filter(element_class != "provirus")
  genes <- if (has_rows(loc)) dplyr::filter(loc, sample %in% samples, tool %in% c("AMRFinderPlus", NA)) else
    tibble::tibble(sample = character(), contig = character(), start = numeric(), end = numeric(), gene = character(), location = character())
  chrom_contigs <- dplyr::bind_rows(dplyr::filter(el, element_class == "provirus") %>% dplyr::select(sample, contig, end),
                                    dplyr::filter(genes, location %in% c("chromosome", "provirus")) %>% dplyr::select(sample, contig, end)) %>%
    dplyr::filter(!paste(sample, contig) %in% paste(whole$sample, whole$contig))
  obs <- chrom_contigs %>% dplyr::group_by(sample) %>% dplyr::summarise(max_end = max(end), .groups = "drop")
  chrom <- tibble::tibble(sample = samples) %>% dplyr::left_join(obs, by = "sample") %>%
    dplyr::left_join(whole %>% dplyr::group_by(sample) %>% dplyr::summarise(mge_bp = sum(length), .groups = "drop"), by = "sample")
  chrom$asm <- if (has_rows(qc)) qc$length[match(chrom$sample, qc$sample)] else NA_real_
  chrom <- chrom %>% dplyr::mutate(length = pmax(dplyr::coalesce(asm - dplyr::coalesce(mge_bp, 0), 0), dplyr::coalesce(max_end, 0)))
  contigs <- whole %>% dplyr::arrange(sample, element_class, dplyr::desc(length)) %>%
    dplyr::mutate(label = dplyr::coalesce(replicon, contig))
  list(chrom = chrom, contigs = contigs,
       pro = dplyr::filter(el, element_class == "provirus"),
       genes = genes)
}

#' Figure: chromosome tracks with proviruses and AMR genes (A) and plasmid / virus contig tracks (B)
#' @param el elements; @param loc AMR locations; @param qc QC summary; @param meta metadata
#' @param max_genomes number of complete genomes drawn
#' @return patchwork or NULL (skip)
plot_replicon_tracks <- function(el, loc, qc, meta, max_genomes = 6) {
  fig <- "mge_replicons"
  if (!has_rows(el)) return(skip_figure(fig, "no geNomad elements"))
  s <- complete_genomes(el, meta, qc, max_genomes, loc)
  if (!length(s)) return(skip_figure(fig, "no single-chromosome assembly with mobile elements"))
  L <- replicon_layout(el, loc, qc, s)
  chr_g <- dplyr::filter(L$genes, location %in% c("chromosome", "provirus"))
  pA <- ggplot2::ggplot() +
    ggplot2::geom_rect(data = L$chrom, ggplot2::aes(xmin = 0, xmax = length / 1e6, ymin = -0.12, ymax = 0.12), fill = "grey85") +
    ggplot2::geom_rect(data = L$pro, ggplot2::aes(xmin = start / 1e6, xmax = end / 1e6, ymin = -0.3, ymax = 0.3,
                                                  fill = element_class)) +
    ggplot2::scale_fill_manual(values = MGE_COLOURS, breaks = "provirus", labels = "Provirus", name = NULL) +
    ggplot2::geom_segment(data = chr_g, ggplot2::aes(x = start / 1e6, xend = start / 1e6, y = 0.32, yend = 0.5), linewidth = 0.3) +
    ggrepel::geom_text_repel(data = chr_g, ggplot2::aes(x = start / 1e6, y = 0.5, label = gene), size = 2.1,
                             fontface = "italic", nudge_y = 0.4, direction = "x", segment.size = 0.2,
                             min.segment.length = 0, seed = 1, max.overlaps = Inf) +
    ggplot2::facet_wrap(~ sample, ncol = 1) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(c(0.01, 0.01))) +
    ggplot2::scale_y_continuous(limits = c(-0.35, 1.4)) +
    ggplot2::labs(x = "Chromosome position (Mb)", y = NULL) + theme_amr() +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                   axis.line.y = ggplot2::element_blank(), legend.position = "top", legend.justification = "left")
  if (!has_rows(L$contigs)) return(tag_panels(patchwork::wrap_plots(list(pA))))
  ct <- L$contigs %>% dplyr::mutate(key = factor(paste(sample, contig), rev(unique(paste(sample, contig)))))
  cg <- L$genes %>% dplyr::filter(location %in% c("plasmid", "virus")) %>%
    dplyr::inner_join(dplyr::select(ct, sample, contig, key), by = c("sample", "contig"))
  pB <- ggplot2::ggplot(ct, ggplot2::aes(y = key)) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = length / 1e3, yend = key, colour = element_class), linewidth = 2.2) +
    ggplot2::geom_point(data = cg, ggplot2::aes(x = (start + end) / 2e3, y = key), shape = 25, size = 1.3,
                        fill = "black", colour = "black", position = ggplot2::position_nudge(y = 0.3)) +
    ggrepel::geom_text_repel(data = cg, ggplot2::aes(x = (start + end) / 2e3, y = key, label = gene), size = 2,
                             fontface = "italic", nudge_y = 0.45, direction = "x", segment.size = 0.15,
                             min.segment.length = 0, seed = 1, max.overlaps = Inf) +
    ggplot2::scale_colour_manual(values = MGE_COLOURS, breaks = MGE_CLASSES, labels = stringr::str_to_sentence, name = NULL) +
    ggplot2::scale_y_discrete(labels = stats::setNames(ct$label, as.character(ct$key))) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(c(0.01, 0.04))) +
    ggplot2::labs(x = "Position (kb)", y = NULL) + theme_amr() +
    ggplot2::theme(legend.position = "top", legend.justification = "left", axis.ticks.y = ggplot2::element_blank())
  tag_panels(patchwork::wrap_plots(list(pA, pB), ncol = 1, heights = c(0.9 * length(s), 0.32 * nrow(ct) + 0.5)))
}
