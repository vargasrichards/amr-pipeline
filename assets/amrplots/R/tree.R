# tree.R - the clonal genealogy of one lineage (ClonalFrame2 medoid tree, modules/phylo.nf) with the
# resistance state of every tip, as a panel of the lineage_dynamics figure.
#
# Trees are <cluster>.medoid.nwk next to the cluster's other phylo outputs; ape parses them. The layout is a
# rectangular phylogram computed here - x = distance from the root along the branches, y = tip order - so no
# tree-drawing package is needed. With --run_dating the BactDating tree (<cluster>.dated.nwk) is drawn
# instead: x is then calendar time and every internal node carries its 95% credible interval
# (<cluster>.node_dates.tsv), so the uncertainty in the dating is part of the panel. Tips carry the state phyloAMR analysed (phylo/phyloamr_traits.tsv:
# laboratory phenotype where one exists, else the genotype prediction) and, next to them, the gain event
# phyloAMR assigned (phylo/phyloamr_clusters.tsv), in the colours of the Muller panel.

TREE_SUFFIX <- ".medoid.nwk"
DATED_SUFFIX <- ".dated.nwk"

#' Find trees below a directory (any depth; report/ and work/ excluded, as for Gubbins)
#' @param outdir pipeline output directory or a flat directory of staged files
#' @param suffix TREE_SUFFIX (ClonalFrame2 medoid) or DATED_SUFFIX (BactDating)
#' @return named character vector of paths; names = cluster ids
locate_trees <- function(outdir, suffix = TREE_SUFFIX) {
  f <- list.files(outdir, pattern = paste0("\\", suffix, "$"), recursive = TRUE, full.names = FALSE)
  f <- f[!grepl("(^|/)(report|work)/", f)]
  f <- f[!duplicated(basename(f))]
  stats::setNames(file.path(outdir, f), substr(basename(f), 1, nchar(basename(f)) - nchar(suffix)))
}

#' Read the trees of one kind below a directory
#' @param outdir output directory; @param suffix TREE_SUFFIX or DATED_SUFFIX
#' @return named list of ape::phylo (empty list when there is none)
read_trees <- function(outdir, suffix = TREE_SUFFIX) {
  p <- locate_trees(outdir, suffix)
  if (!length(p) || !requireNamespace("ape", quietly = TRUE)) return(list())
  tr <- lapply(p, function(f) tryCatch(ape::read.tree(f), error = function(e) {
    message("tree ", f, ": ", conditionMessage(e)); NULL }))
  Filter(function(x) inherits(x, "phylo") && length(x$tip.label) > 2, tr)
}

#' Every tree below a directory: the ClonalFrame2 medoid trees, the BactDating ones and their node dates
#'
#' `dates` is phylo/node_dates.tsv (collated) or the per-cluster files, split by cluster; its `node` column
#' is the ape node index of the dated tree, so x can be swapped for the date without touching the topology.
#' @param outdir output directory
#' @return list(medoid, dated, dates) or NULL when there is no tree at all
load_trees <- function(outdir) {
  med <- read_trees(outdir, TREE_SUFFIX)
  dat <- read_trees(outdir, DATED_SUFFIX)
  if (!length(med) && !length(dat)) return(NULL)
  nd <- NULL
  f <- list.files(outdir, pattern = "node_dates\\.tsv$", recursive = TRUE, full.names = FALSE)
  f <- f[!grepl("(^|/)(report|work)/", f)]
  if (length(f)) {
    x <- dplyr::bind_rows(lapply(file.path(outdir, f[!duplicated(basename(f))]), read_tsv_chr))
    if (has_rows(x) && all(c("cluster", "node", "date") %in% names(x))) {
      # the collated phylo/node_dates.tsv and the per-cluster copies hold the same rows: keep one of each
      x <- dplyr::distinct(num_cols(x, c("node", "date", "lower", "upper", "is_tip", "support")),
                           cluster, node, .keep_all = TRUE)
      nd <- split(x, x$cluster)
    }
  }
  list(medoid = med, dated = dat, dates = nd)
}

#' Does a node_dates.tsv index this tree?
#'
#' ape numbers the nodes of a tree it reads in the order the Newick text mentions them, so a table written
#' against another numbering of the same topology would place the nodes at the wrong dates and the drawing
#' would cross itself.  Two checks catch that: the tip rows must name the tree's own tips, and no branch may
#' run backwards in time.
#' @param tr ape::phylo; @param dates node_dates.tsv rows of this cluster; @param x date per node index
dates_index_tree <- function(tr, dates, x) {
  n <- length(tr$tip.label)
  if (is.null(x) || anyNA(x)) return(FALSE)
  if ("label" %in% names(dates) &&
      !identical(as.character(dates$label[match(seq_len(n), dates$node)]), tr$tip.label)) return(FALSE)
  all(x[tr$edge[, 2]] >= x[tr$edge[, 1]] - 1e-6)
}

#' Rectangular phylogram layout of a tree
#'
#' The tree is ladderized first (ape::ladderize), which is what makes a large tree readable: sibling clades
#' are ordered by size, so the backbone runs cleanly down one side instead of zig-zagging. x is then the
#' distance from the root along the branches (or any per-node value, e.g. BactDating dates), y the tip order
#' of a cladewise traversal, and an internal node sits at the mean y of its children.
#' @param tr ape::phylo
#' @param x x of every node (length tips + internal; NULL = distance from the root), e.g. BactDating dates
#' @param ladderize order sibling clades by size before laying out
#' @return list(segments, tips = tibble(label, x, y), nodes = tibble(node, x, y, is_tip), order = node map
#'   from the input tree's node indices to the laid-out tree's)
tree_layout <- function(tr, x = NULL, ladderize = TRUE) {
  n <- length(tr$tip.label)
  if (!is.null(x)) stopifnot(length(x) == n + tr$Nnode)
  if (ladderize) {
    # ladderize() keeps tip indices but reorders edges; carry x by node index through the same tree
    tr2 <- ape::ladderize(tr)
    if (!is.null(x)) {
      # node indices are unchanged by ladderize (it only reorders the edge matrix), so x travels as is
      stopifnot(identical(tr2$tip.label, tr$tip.label))
    }
    tr <- tr2
  }
  if (is.null(x)) x <- ape::node.depth.edgelength(tr)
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
       tips = tibble::tibble(label = tr$tip.label, x = x[seq_len(n)], y = y[seq_len(n)]),
       nodes = tibble::tibble(node = seq_along(x), x = x, y = y, is_tip = seq_along(x) <= n))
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
#' @param dates node_dates.tsv rows of this cluster (node, date, lower, upper, support) or NULL: with them
#'   the x axis is calendar time and every internal node carries BactDating's 95% credible interval
#' @param min_support print the clade posterior support (as a percentage) at every node where it is at least
#'   this (NA = never); support comes from the ClonalFrame2 MCMC (cf2_summary.R), via `dates$support` or the
#'   tree's node labels
#' @param label_tips label the tips (only sensible for a small tree)
#' @return ggplot or NULL (skip)
plot_lineage_tree <- function(tr, traits, clades = NULL, drug = NULL, cluster = NULL, cols = NULL,
                              dates = NULL, min_support = 0, label_tips = FALSE) {
  if (!inherits(tr, "phylo")) return(skip_figure("lineage_tree", "no ClonalFrame2 tree (run_phylo = false?)"))
  if (!requireNamespace("ape", quietly = TRUE)) return(skip_figure("lineage_tree", "ape is not installed"))
  nn <- length(tr$tip.label) + tr$Nnode
  dated <- has_rows(dates) && all(c("node", "date") %in% names(dates)) && nrow(dates) == nn
  xv <- if (dated) dates$date[match(seq_len(nn), dates$node)] else NULL
  if (dated && !dates_index_tree(tr, dates, xv)) {
    message("tree ", cluster %||% "", ": node_dates.tsv does not index this tree; drawing it undated")
    dated <- FALSE; xv <- NULL
  }
  L <- tree_layout(tr, xv)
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
  # the strip sits just right of the tips: a fraction of the axis RANGE (x is a date on a dated tree)
  span <- diff(range(c(L$segments$x, L$segments$xend, tips$x), na.rm = TRUE))
  gap <- if (is.finite(span) && span > 0) 0.04 * span else 0.06 * max(c(tips$x, 1e-9))
  mark <- dplyr::filter(tips, !is.na(kind), kind != "background")
  ci <- if (dated && all(c("lower", "upper") %in% names(dates)))
    dplyr::inner_join(dplyr::filter(L$nodes, !is_tip), dplyr::select(dates, node, lower, upper), by = "node") else NULL
  # node support: the dated table's column where there is one, else the tree's own node labels
  sup <- NULL
  if (!is.na(min_support)) {
    sv <- if (dated && "support" %in% names(dates)) dates$support[match(L$nodes$node, dates$node)] else
      c(rep(NA_real_, length(tr$tip.label)), suppressWarnings(as.numeric(tr$node.label %||% rep(NA, tr$Nnode))))
    if (length(sv) == nrow(L$nodes) && any(is.finite(sv)))
      sup <- dplyr::filter(dplyr::mutate(L$nodes, support = sv), !is_tip, is.finite(support),
                           support >= min_support)
  }
  p <- ggplot2::ggplot() +
    (if (has_rows(ci)) ggplot2::geom_segment(data = ci, ggplot2::aes(x = lower, xend = upper, y = y, yend = y),
                                             linewidth = 0.5, colour = "#1f6f8b", alpha = 0.25) else NULL) +
    ggplot2::geom_segment(data = L$segments, ggplot2::aes(x, y, xend = xend, yend = yend),
                          linewidth = 0.25, colour = "grey45") +
    (if (has_rows(sup)) ggplot2::geom_text(data = sup, ggplot2::aes(x, y, label = round(100 * support)),
                                           hjust = 1.15, vjust = -0.3, size = 1.5, colour = "black") else NULL) +
    ggplot2::geom_point(data = dplyr::filter(tips, !is.na(call)),
                        ggplot2::aes(x, y, colour = factor(call, lv)), size = 1.1) +
    ggplot2::scale_colour_manual(values = CALL_COLOURS[lv], name = NULL, drop = FALSE)
  if (nrow(mark)) {
    mc <- if (is.null(cols)) NULL else cols[intersect(unique(mark$identity), names(cols))]
    p <- p + ggplot2::geom_point(data = mark, ggplot2::aes(x = max(tips$x) + gap, y = y, fill = identity),
                                 shape = 22, size = 1.4, stroke = 0, show.legend = FALSE) +
      (if (length(mc)) ggplot2::scale_fill_manual(values = mc) else ggplot2::scale_fill_discrete())
  }
  if (label_tips) p <- p + ggplot2::geom_text(data = tips, ggplot2::aes(x + gap * 0.35, y, label = label),
                                              hjust = 0, size = 1.5, colour = "black")
  p + ggplot2::scale_y_continuous(breaks = NULL, expand = ggplot2::expansion(add = 0.8)) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.01, 0.1))) +
    ggplot2::labs(x = if (dated) "Year" else "Substitutions per site",
                  y = cluster_label(cluster %||% "")) + theme_amr() +
    ggplot2::theme(axis.line.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                   legend.position = "right", legend.key.size = grid::unit(7, "pt"))
}

#' Lineages to draw in the lineage_trees figure: the largest trees first
#' @param trees load_trees() output; @param top_n lineages kept; @param min_tips smallest tree drawn
#' @return character vector of cluster ids
tree_clusters <- function(trees, top_n = 6, min_tips = 10) {
  if (is.null(trees)) return(character())
  have <- unique(c(names(trees$dated), names(trees$medoid)))
  n <- vapply(have, function(c) {
    tr <- trees$dated[[c]] %||% trees$medoid[[c]]
    if (is.null(tr)) 0L else length(tr$tip.label)
  }, 0L)
  utils::head(have[order(-n)][n[order(-n)] >= min_tips], top_n)
}

#' Figure: one tree per lineage, the largest first (the same panel as lineage_dynamics C, repeated)
#'
#' Panels share the x axis only when every tree is dated; otherwise each keeps its own, because a calendar
#' year and a substitution distance are not comparable. Panel heights follow the number of tips.
#' @param trees load_trees() output; @param traits phyloamr_traits.tsv or NULL
#' @param clades muller_identities() output or NULL; @param drug antibiotic for the tip states
#' @param cols Muller identity colours or NULL; @param top_n lineages drawn; @param min_tips smallest tree
#' @param min_support lowest support printed at a node
#' @return patchwork or NULL (skip)
plot_lineage_trees <- function(trees, traits, clades = NULL, drug = NULL, cols = NULL, top_n = 6,
                               min_tips = 10, min_support = 0) {
  cl <- tree_clusters(trees, top_n, min_tips)
  if (!length(cl)) return(skip_figure("lineage_trees", "no lineage tree (run_phylo = false?)"))
  panels <- lapply(cl, function(c) {
    tt <- if (!is.null(trees$dated[[c]])) list(tree = trees$dated[[c]], dates = trees$dates[[c]]) else
      list(tree = trees$medoid[[c]], dates = NULL)
    p <- plot_lineage_tree(tt$tree, traits, clades, drug, c, cols, tt$dates, min_support)
    if (!is.null(p)) p + ggplot2::theme(legend.position = "none") else NULL
  })
  keep <- !vapply(panels, is.null, TRUE)
  if (!any(keep)) return(skip_figure("lineage_trees", "no tree could be drawn"))
  panels <- panels[keep]; cl <- cl[keep]
  n_tip <- vapply(cl, function(c) length((trees$dated[[c]] %||% trees$medoid[[c]])$tip.label), 0L)
  # the first panel keeps the legend (the states and the support mark are the same in every panel)
  panels[[1]] <- panels[[1]] + ggplot2::theme(legend.position = "right")
  tag_panels(patchwork::wrap_plots(panels, ncol = 1, heights = pmax(1, n_tip)))
}
