# recombination.R - Gubbins results per lineage cluster (gubbins/<cluster>/<cluster>.*).
#
# Formats (Gubbins 3.x, written by libgubbins):
#   <cluster>.per_branch_statistics.csv  TAB-separated despite the extension; one row per tree node (tips are
#     sample names, internal nodes "Node_<n>"): Node, Total SNPs, Number of SNPs Inside Recombinations, Number of
#     SNPs Outside Recombinations, Number of Recombination Blocks, Bases in Recombinations Including Gaps, ...,
#     r/m, rho/theta, Genome Length, Bases in Clonal Frame.
#   <cluster>.recombination_predictions.gff  "##sequence-region SEQUENCE 1 <alignment length>", then one line per
#     block: SEQUENCE GUBBINS CDS <start> <end> 0.000 . 0 node="<parent>-><child>";neg_log_likelihood=..;
#     taxa="<space-separated tips>";snp_count="<n>";
# Coordinates are positions in the cluster's reference-mapped alignment (SKA2, reference = best assembly in
# the cluster), so they are comparable within a cluster only approximately across clusters.

GUBBINS_STATS_SUFFIX <- ".per_branch_statistics.csv"
GUBBINS_GFF_SUFFIX <- ".recombination_predictions.gff"

#' Find Gubbins outputs below a directory (any depth; report/ and work/ excluded)
#' @param outdir pipeline output directory or a flat directory of staged files
#' @return list(stats = named paths, gff = named paths); names = cluster ids
locate_gubbins <- function(outdir) {
  # exclusions apply to paths below outdir: an absolute path may itself contain work/ (Nextflow task dirs, CI runners)
  f <- list.files(outdir, pattern = "\\.(per_branch_statistics\\.csv|recombination_predictions\\.gff)$",
                  recursive = TRUE, full.names = FALSE)
  f <- file.path(outdir, f[!grepl("(^|/)(report|work)/", f)])
  pick <- function(suffix) {
    x <- f[endsWith(f, suffix)]
    x <- x[!duplicated(basename(x))]
    stats::setNames(x, substr(basename(x), 1, nchar(basename(x)) - nchar(suffix)))
  }
  list(stats = pick(GUBBINS_STATS_SUFFIX), gff = pick(GUBBINS_GFF_SUFFIX))
}

#' Column of a data frame whose name matches a regex (case-insensitive), as numeric; NA column if absent
#' @param df data frame; @param pattern regex
col_like <- function(df, pattern) {
  i <- grep(pattern, names(df), ignore.case = TRUE)
  if (!length(i)) return(rep(NA_real_, nrow(df)))
  suppressWarnings(as.numeric(df[[i[1]]]))
}

#' Read one per_branch_statistics file (tab-separated; comma-separated accepted)
#' @param path file; @param cluster cluster id
#' @return tibble cluster, node, is_tip, snps_total, snps_in, snps_out, n_blocks, bases_in_rec, r_m, genome_length
read_gubbins_stats <- function(path, cluster) {
  first <- readLines(path, n = 1, warn = FALSE)
  delim <- if (grepl("\t", first)) "\t" else ","
  x <- readr::read_delim(path, delim = delim, col_types = readr::cols(.default = "c"), progress = FALSE,
                         show_col_types = FALSE, na = c("", "NA"))
  if (!nrow(x)) return(NULL)
  tibble::tibble(cluster = cluster, node = x[[1]], is_tip = !grepl("^(Node_|internal_)", x[[1]]),
                 snps_total = col_like(x, "^total snps"), snps_in = col_like(x, "snps inside"),
                 snps_out = col_like(x, "snps outside"), n_blocks = col_like(x, "number of recombination"),
                 bases_in_rec = col_like(x, "^bases in recombinations( excluding gaps)?$"),
                 r_m = col_like(x, "^r/m$"), genome_length = col_like(x, "^genome length$"))
}

#' Read one recombination_predictions.gff
#' @param path file; @param cluster cluster id
#' @return tibble cluster, start, end, node, n_taxa, snp_count, aln_length (NULL when no blocks)
read_gubbins_gff <- function(path, cluster) {
  L <- readLines(path, warn = FALSE)
  reg <- regmatches(L, regexec("^##sequence-region\\s+\\S+\\s+\\d+\\s+(\\d+)", L))
  len <- suppressWarnings(as.numeric(unlist(lapply(reg, `[`, 2))))
  len <- if (length(len[!is.na(len)])) len[!is.na(len)][1] else NA_real_
  b <- L[!startsWith(L, "#") & nzchar(L)]
  if (!length(b)) return(tibble::tibble(cluster = character(), start = numeric(), end = numeric(), node = character(),
                                        n_taxa = integer(), snp_count = numeric(), aln_length = numeric()))
  p <- strsplit(b, "\t", fixed = TRUE)
  attr <- vapply(p, function(z) if (length(z) >= 9) z[9] else "", "")
  get <- function(key) { m <- regmatches(attr, regexec(paste0(key, "=\"([^\"]*)\""), attr)); vapply(m, function(z) if (length(z) > 1) z[2] else NA_character_, "") }
  taxa <- trimws(get("taxa"))
  tibble::tibble(cluster = cluster, start = as.numeric(vapply(p, `[`, "", 4)), end = as.numeric(vapply(p, `[`, "", 5)),
                 node = get("node"), n_taxa = ifelse(is.na(taxa) | taxa == "", NA_integer_, lengths(strsplit(taxa, "\\s+"))),
                 snp_count = suppressWarnings(as.numeric(get("snp_count"))), aln_length = len)
}

#' Load every Gubbins cluster below `outdir`
#' @param outdir output directory
#' @return list(stats, blocks) or NULL when no Gubbins output exists
load_gubbins <- function(outdir) {
  loc <- locate_gubbins(outdir)
  if (!length(loc$stats) && !length(loc$gff)) return(NULL)
  stats <- purrr::imap_dfr(loc$stats, ~ tryCatch(read_gubbins_stats(.x, .y), error = function(e) { message("gubbins stats ", .y, ": ", conditionMessage(e)); NULL }))
  blocks <- purrr::imap_dfr(loc$gff, ~ tryCatch(read_gubbins_gff(.x, .y), error = function(e) { message("gubbins gff ", .y, ": ", conditionMessage(e)); NULL }))
  list(stats = if (has_rows(stats)) stats else NULL, blocks = if (has_rows(blocks)) blocks else NULL)
}

#' Cluster label for display: the part after "<species_key>__"
#' @param x cluster ids
cluster_label <- function(x) sub("^.*__", "", x)

#' Per-cluster recombination summary
#' @param g load_gubbins() result; @param cs read_cluster_summary() output or NULL
#' @return tibble cluster, label, n_genomes, n_branches, snps_in, snps_out, r_m, n_blocks, bases_in_rec, genome_length
recombination_summary <- function(g, cs = NULL) {
  if (is.null(g) || !has_rows(g$stats)) return(NULL)
  out <- g$stats %>% dplyr::group_by(cluster) %>% dplyr::summarise(
    n_genomes = sum(is_tip), n_branches = dplyr::n(), snps_in = sum(snps_in, na.rm = TRUE),
    snps_out = sum(snps_out, na.rm = TRUE), n_blocks = sum(n_blocks, na.rm = TRUE),
    bases_in_rec = sum(bases_in_rec, na.rm = TRUE), genome_length = max(genome_length, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(r_m = ifelse(snps_out > 0, snps_in / snps_out, NA_real_), label = cluster_label(cluster),
                  genome_length = ifelse(is.finite(genome_length), genome_length, NA_real_))
  if (has_rows(cs)) out <- dplyr::left_join(out, dplyr::select(cs, cluster, n_total, subsampled), by = "cluster")
  dplyr::relocate(out, cluster, label)
}

#' Recombination-block density along the alignment, per cluster
#' @param blocks block table; @param n_bins bins per cluster alignment
#' @return tibble cluster, mid (bp), width (bp), blocks (number of blocks overlapping the bin)
recombination_density <- function(blocks, n_bins = 200) {
  if (!has_rows(blocks)) return(NULL)
  purrr::map_dfr(split(blocks, blocks$cluster), function(b) {
    len <- dplyr::coalesce(b$aln_length[1], max(b$end))
    w <- max(1, ceiling(len / n_bins))
    lo <- seq(1, len, by = w)
    hits <- vapply(lo, function(s) sum(b$start <= s + w - 1 & b$end >= s), 0)
    tibble::tibble(cluster = b$cluster[1], mid = lo + w / 2, width = w, blocks = hits)
  })
}

#' Figure: r/m per cluster (A) and recombination hotspots along each cluster's alignment (B)
#' @param g load_gubbins() result; @param cs cluster summary or NULL; @param max_clusters clusters shown
#' @return patchwork or NULL (skip)
plot_recombination <- function(g, cs = NULL, max_clusters = 25) {
  s <- recombination_summary(g, cs)
  if (!has_rows(s)) return(skip_figure("recombination", "no Gubbins output (run_gubbins = false?)"))
  s <- s %>% dplyr::arrange(dplyr::desc(n_genomes)) %>% utils::head(max_clusters)
  lv <- rev(s$cluster)
  labs <- stats::setNames(sprintf("%s (%d)", s$label, s$n_genomes), s$cluster)
  pA <- ggplot2::ggplot(dplyr::mutate(s, cluster = factor(cluster, lv)), ggplot2::aes(r_m, cluster)) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = r_m, yend = cluster), linewidth = 0.4, colour = "grey60") +
    ggplot2::geom_point(size = 1.6, colour = "#c07a1e") +
    ggplot2::scale_y_discrete(labels = labs) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(c(0, 0.08))) +
    ggplot2::labs(x = "r/m", y = NULL) + theme_amr()
  dens <- recombination_density(g$blocks)
  dens <- if (has_rows(dens)) dplyr::filter(dens, cluster %in% s$cluster) else NULL
  if (!has_rows(dens)) return(combine_panels(list(pA)))
  pB <- ggplot2::ggplot(dplyr::mutate(dens, cluster = factor(cluster, lv)),
                        ggplot2::aes(x = mid / 1e6, y = cluster, width = width / 1e6, fill = blocks)) +
    ggplot2::geom_tile(height = 0.8) +
    ggplot2::scale_fill_distiller(palette = "YlOrRd", direction = 1, trans = "sqrt", name = "Blocks",
                                  breaks = int_breaks) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(c(0, 0.01))) +
    ggplot2::labs(x = "Alignment position (Mb)", y = NULL) + theme_amr() +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                   axis.line.y = ggplot2::element_blank(), panel.background = ggplot2::element_rect(fill = "grey95", colour = NA))
  combine_panels(list(pA, pB), nrow = 1, widths = c(1, 3))
}
