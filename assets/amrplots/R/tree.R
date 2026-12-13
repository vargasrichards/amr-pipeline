# tree.R - the clonal genealogy of one lineage (ClonalFrame2 medoid tree, modules/phylo.nf) with the
# resistance state of every tip, as a panel of the lineage_dynamics figure.
#
# Trees are <cluster>.medoid.nwk next to the cluster's other phylo outputs; ape parses them. The layout is a
# rectangular phylogram computed here - x = distance from the root along the branches, y = tip order - so no
# tree-drawing package is needed. Tips carry the state phyloAMR analysed (phylo/phyloamr_traits.tsv:
# laboratory phenotype where one exists, else the genotype prediction) and, next to them, the gain event
# phyloAMR assigned (phylo/phyloamr_clusters.tsv), in the colours of the Muller panel.

TREE_SUFFIX <- ".medoid.nwk"

#' Find the medoid trees below a directory (any depth; report/ and work/ excluded, as for Gubbins)
#' @param outdir pipeline output directory or a flat directory of staged files
#' @return named character vector of paths; names = cluster ids
locate_trees <- function(outdir) {
  f <- list.files(outdir, pattern = paste0("\\", TREE_SUFFIX, "$"), recursive = TRUE, full.names = FALSE)
  f <- f[!grepl("(^|/)(report|work)/", f)]
  f <- f[!duplicated(basename(f))]
  stats::setNames(file.path(outdir, f), substr(basename(f), 1, nchar(basename(f)) - nchar(TREE_SUFFIX)))
}

#' Read every medoid tree below a directory
#' @param outdir output directory
#' @return named list of ape::phylo, or NULL when there is none
load_trees <- function(outdir) {
  p <- locate_trees(outdir)
  if (!length(p) || !requireNamespace("ape", quietly = TRUE)) return(NULL)
  tr <- lapply(p, function(f) tryCatch(ape::read.tree(f), error = function(e) {
    message("tree ", f, ": ", conditionMessage(e)); NULL }))
  tr <- Filter(function(x) inherits(x, "phylo") && length(x$tip.label) > 2, tr)
  if (!length(tr)) NULL else tr
}

#' Rectangular phylogram layout of a tree
#'
#' x is the distance from the root along the branches, y the tip order of a cladewise traversal; an internal
#' node sits at the mean y of its children. Returned as the segments to draw and the tip positions.
#' @param tr ape::phylo
#' @return list(segments = tibble(x, xend, y, yend), tips = tibble(label, x, y))
tree_layout <- function(tr) {
  n <- length(tr$tip.label)
  x <- ape::node.depth.edgelength(tr)
  e <- ape::reorder.phylo(tr, "cladewise")$edge
  y <- rep(NA_real_, n + tr$Nnode)
  y[e[e[, 2] <= n, 2]] <- seq_len(n)
  for (i in rev(seq_len(nrow(e)))) {            # cladewise reversed: every child is placed before its parent
    p <- e[i, 1]
    y[p] <- mean(y[e[e[, 1] == p, 2]])
  }
  # vectors first: inside tibble() a later argument would see the columns just created, not these
  xp <- x[e[, 1]]; xc <- x[e[, 2]]; yc <- y[e[, 2]]
  horiz <- tibble::tibble(x = xp, xend = xc, y = yc, yend = yc)
  nodes <- unique(e[, 1])
  xn <- x[nodes]
  y0 <- vapply(nodes, function(p) min(y[e[e[, 1] == p, 2]]), 0)
  y1 <- vapply(nodes, function(p) max(y[e[e[, 1] == p, 2]]), 0)
  vert <- tibble::tibble(x = xn, xend = xn, y = y0, yend = y1)
  list(segments = dplyr::bind_rows(horiz, vert),
       tips = tibble::tibble(label = tr$tip.label, x = x[seq_len(n)], y = y[seq_len(n)]))
}

#' Call label of a phyloAMR trait row, in the CALL_COLOURS vocabulary
#' @param state 1 (resistant) / 0; @param basis "lab" or "predicted"
tree_state_label <- function(state, basis) {
  b <- ifelse(tolower(tidyr::replace_na(basis, "predicted")) == "lab", "lab", "predicted")
  ifelse(as.numeric(state) > 0, paste0("R (", b, ")"), paste0("S (", b, ")"))
}

#' Figure: one lineage's clonal genealogy, tips coloured by resistance state
#'
#' The strip right of the tips is the gain event phyloAMR assigned to each tip (phylogenetic cluster or
#' singleton), in the Muller panel's colours; tips on the lineage background carry no mark.
#' @param tr ape::phylo (one medoid tree); @param traits phyloamr_traits.tsv (sample, drug, state, basis)
#' @param clades muller_identities() output or NULL; @param drug antibiotic to show
#' @param cluster cluster id of the tree (for the axis label); @param cols Muller identity colours or NULL
#' @return ggplot or NULL (skip)
plot_lineage_tree <- function(tr, traits, clades = NULL, drug = NULL, cluster = NULL, cols = NULL) {
  if (!inherits(tr, "phylo")) return(skip_figure("lineage_tree", "no ClonalFrame2 tree (run_phylo = false?)"))
  if (!requireNamespace("ape", quietly = TRUE)) return(skip_figure("lineage_tree", "ape is not installed"))
  L <- tree_layout(tr)
  tips <- L$tips
  if (has_rows(traits) && all(c("sample", "drug", "state") %in% names(traits))) {
    tr_d <- traits
    if (!is.null(drug) && nzchar(drug)) tr_d <- dplyr::filter(tr_d, drug == !!drug)
    if (!"basis" %in% names(tr_d)) tr_d$basis <- "predicted"
    tips <- dplyr::left_join(tips, dplyr::transmute(tr_d, label = sample,
                                                    call = tree_state_label(state, basis)), by = "label")
  }
  if (!"call" %in% names(tips)) tips$call <- NA_character_
  if (has_rows(clades)) tips <- dplyr::left_join(tips, dplyr::transmute(clades, label = sample, identity,
                                                                        kind), by = "label")
  if (!"identity" %in% names(tips)) { tips$identity <- NA_character_; tips$kind <- NA_character_ }
  lv <- intersect(CALL_LEVELS, unique(stats::na.omit(tips$call)))
  gap <- 0.06 * max(c(tips$x, 1e-9))
  mark <- dplyr::filter(tips, !is.na(kind), kind != "background")
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = L$segments, ggplot2::aes(x, y, xend = xend, yend = yend),
                          linewidth = 0.25, colour = "grey45") +
    ggplot2::geom_point(data = dplyr::filter(tips, !is.na(call)),
                        ggplot2::aes(x, y, colour = factor(call, lv)), size = 1.1) +
    ggplot2::scale_colour_manual(values = CALL_COLOURS[lv], name = NULL, drop = FALSE)
  if (nrow(mark)) {
    mc <- if (is.null(cols)) NULL else cols[intersect(unique(mark$identity), names(cols))]
    p <- p + ggplot2::geom_point(data = mark, ggplot2::aes(x = max(tips$x) + gap, y = y, fill = identity),
                                 shape = 22, size = 1.4, stroke = 0, show.legend = FALSE) +
      (if (length(mc)) ggplot2::scale_fill_manual(values = mc) else ggplot2::scale_fill_discrete())
  }
  p + ggplot2::scale_y_continuous(breaks = NULL, expand = ggplot2::expansion(add = 0.8)) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.01, 0.1))) +
    ggplot2::labs(x = "Substitutions per site", y = cluster_label(cluster %||% "")) + theme_amr() +
    ggplot2::theme(axis.line.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                   legend.position = "right", legend.key.size = grid::unit(7, "pt"))
}
