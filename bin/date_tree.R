#!/usr/bin/env Rscript
# date_tree.R - put one lineage's ClonalFrame2 medoid tree on a calendar-time axis with BactDating
# (Didelot et al. 2018, NAR 46:e134), which runs its own MCMC and so returns a credible interval for the
# date of every node, not a point estimate.
#
# Inputs : --tree     <cluster>.medoid.nwk (branch lengths in substitutions per site)
#          --metadata metadata.tsv (CONTRACT: requested / sample, collection_year); tips without a year are dated by
#                     the model, and the run is skipped when fewer than --min-dates tips have one
#          --alignment the cluster's SKA alignment (optional): BactDating counts substitutions while the
#                     ClonalFrame2 tree measures them per site, so branch lengths are scaled by its length
#          --cluster  cluster id (written into every table)
# Outputs: <stem>.dated.nwk      the dated tree (branch lengths in years, root at root_date below)
#          <stem>.node_dates.tsv node, label, is_tip, date, lower, upper, support (ape node order of the
#                     DATED tree; BactDating may re-root, so the medoid tree's clade posterior support is
#                     carried across by descendant tip set, not by node index)
#          <stem>.dating.tsv     cluster, parameter, value: rate, sigma, root date, dated tips, DIC, settings
# Nothing is written when the tree cannot be dated; the caller treats that as "no dated tree".
#
# Usage: date_tree.R --tree t.nwk --metadata metadata.tsv --cluster GPSC1 --stem GPSC1 [--iterations 10000]
#        [--model arc] [--min-dates 5] [--seed 1]

suppressPackageStartupMessages({ library(ape); library(BactDating) })
`%||%` <- function(a, b) if (is.null(a)) b else a

args <- commandArgs(trailingOnly = TRUE)
if (any(args %in% c("-h", "--help"))) {
  cat("Usage: date_tree.R --tree t.nwk --metadata metadata.tsv --cluster ID --stem STEM",
      "[--iterations N] [--model arc|poisson|negbin|strictgamma|relaxedgamma|mixedgamma|arc|carc]",
      "[--min-dates N] [--seed N]\n")
  quit(status = 0)
}
opt <- list(tree = NULL, metadata = NULL, alignment = NULL, cluster = "cluster", stem = "cluster",
            iterations = 10000, model = "arc", `min-dates` = 5, seed = 1)
i <- 1
while (i <= length(args)) {
  k <- sub("^--", "", args[i])
  if (!k %in% names(opt)) stop("unknown option: ", args[i])
  opt[[k]] <- args[i + 1]; i <- i + 2
}
for (k in c("iterations", "min-dates", "seed")) opt[[k]] <- as.numeric(opt[[k]])
opt$min_dates <- opt$`min-dates`

tr <- ape::read.tree(opt$tree)
if (inherits(tr, "multiPhylo")) tr <- tr[[1]]
if (!inherits(tr, "phylo") || length(tr$tip.label) < 4) {
  message("skip dating ", opt$cluster, ": fewer than 4 tips"); quit(status = 0)
}

md <- utils::read.delim(opt$metadata, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE,
                        colClasses = "character", na.strings = c("", "NA"))
# the CONTRACT metadata key is "requested" (read_metadata() renames it to sample)
key <- intersect(c("sample", "requested"), names(md))[1]
if (is.na(key) || !"collection_year" %in% names(md)) {
  message("skip dating ", opt$cluster, ": metadata has no sample / collection_year"); quit(status = 0)
}
year <- suppressWarnings(as.numeric(md$collection_year))
dates <- year[match(tr$tip.label, md[[key]])]
n_dated <- sum(!is.na(dates))
if (n_dated < opt$min_dates) {
  message(sprintf("skip dating %s: %d of %d tips have a collection year (< --min-dates %d)",
                  opt$cluster, n_dated, length(tr$tip.label), opt$min_dates))
  quit(status = 0)
}
if (length(unique(stats::na.omit(dates))) < 2) {
  message("skip dating ", opt$cluster, ": every dated tip has the same collection year"); quit(status = 0)
}

# BactDating counts substitutions, the ClonalFrame2 tree measures them per site: scale by the alignment
# length so the clock models see counts, and report the rate per site again below
aln_len <- NA_real_
if (!is.null(opt$alignment) && file.exists(opt$alignment)) {
  L <- readLines(opt$alignment, warn = FALSE)
  seq1 <- L[seq_along(L) > which(startsWith(L, ">"))[1]]
  seq1 <- seq1[seq_len(max(0, which(c(startsWith(seq1, ">"), TRUE))[1] - 1))]
  aln_len <- sum(nchar(seq1))
  if (is.finite(aln_len) && aln_len > 0) tr$edge.length <- tr$edge.length * aln_len else aln_len <- NA_real_
}
if (is.na(aln_len)) message("note: no alignment length for ", opt$cluster, "; dating the tree as given")

tr0 <- tr                        # the medoid tree, whose node labels hold the clade posterior support
set.seed(opt$seed)
res <- bactdate(tr, dates, nbIts = opt$iterations, model = opt$model, showProgress = FALSE)
dt <- res$tree
nd <- dt$root.time + ape::node.depth.edgelength(dt)
ci <- res$CI
if (is.null(ci) || nrow(ci) != length(nd)) ci <- cbind(nd, nd)   # no interval: a point estimate per node
n <- length(dt$tip.label)

#' Tip set of every internal node, as a key: element i is node i + ntip (prop.part's own order)
#' @param tr ape::phylo (reordered cladewise so the element order is the node order)
clade_keys <- function(tr) {
  tr <- ape::reorder.phylo(tr, "cladewise")
  vapply(ape::prop.part(tr), function(i) paste(sort(tr$tip.label[i]), collapse = "\r"), "")
}

#' Node index in `from` of every node of `to` (tips by label, internal nodes by tip set)
#'
#' ape numbers the nodes of a tree it reads in the order the Newick text mentions them, which is not the
#' numbering of the tree the text was written from unless that tree happened to be cladewise with ascending
#' tip indices.  Anything held per node (dates, credible intervals) has to travel through this map before it
#' is written next to the tree, or the table will index a different tree from the file.
#' @return integer vector, length ntip(to) + Nnode(to); NA where a node has no counterpart
node_map <- function(from, to) {
  n <- length(to$tip.label)
  c(match(to$tip.label, from$tip.label),
    length(from$tip.label) + match(clade_keys(to), clade_keys(from)))
}

#' Clade posterior support of `from` (node labels written by cf2_summary.R) mapped onto `to` by tip set
#' @return numeric, one value per internal node of `to` (NA where the clade is absent from `from`)
map_support <- function(from, to) {
  out <- rep(NA_real_, to$Nnode)
  lab <- suppressWarnings(as.numeric(from$node.label))
  if (is.null(from$node.label) || !any(is.finite(lab))) return(out)
  kf <- clade_keys(from); kt <- clade_keys(to)
  m <- match(kt, kf)
  out[!is.na(m)] <- lab[m[!is.na(m)]]
  # an unrooted clade and its complement are the same split: try the complement where no match was found
  miss <- which(is.na(m))
  if (length(miss)) {
    allt <- sort(to$tip.label)
    comp <- vapply(strsplit(kt[miss], "\r", fixed = TRUE),
                   function(z) paste(setdiff(allt, z), collapse = "\r"), "")
    m2 <- match(comp, kf)
    out[miss[!is.na(m2)]] <- lab[m2[!is.na(m2)]]
  }
  out
}

write_tsv <- function(df, path) write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
# the Newick round trip renumbers the nodes (node_map()), so take the detour here and carry the dates and
# their intervals through the same permutation: node_dates.tsv then indexes the tree that is on disk
nwk <- ape::write.tree(dt)
dt2 <- ape::read.tree(text = nwk)
dt2$root.time <- dt$root.time
m <- node_map(dt, dt2)
stopifnot(!anyNA(m), length(m) == length(nd))
nd <- nd[m]; ci <- ci[m, , drop = FALSE]; dt <- dt2
stopifnot(all(nd[dt$edge[, 2]] >= nd[dt$edge[, 1]] - 1e-6))   # no branch runs backwards in time
writeLines(nwk, paste0(opt$stem, ".dated.nwk"))
sup <- map_support(tr0, dt)
write_tsv(data.frame(cluster = opt$cluster, node = seq_along(nd),
                     label = c(dt$tip.label, rep("", dt$Nnode)), is_tip = as.integer(seq_along(nd) <= n),
                     date = round(nd, 4), lower = round(ci[, 1], 4), upper = round(ci[, 2], 4),
                     support = c(rep(NA_real_, n), round(sup, 4)),
                     stringsAsFactors = FALSE),
          paste0(opt$stem, ".node_dates.tsv"))

rec <- res$record
pick <- function(col) if (!is.null(rec) && col %in% colnames(rec)) stats::median(rec[, col]) else NA_real_
write_tsv(data.frame(cluster = opt$cluster,
                     parameter = c("rate_per_genome_per_year", "rate_per_site_per_year", "sigma",
                                   "root_date", "root_lower", "root_upper", "n_tips", "n_dated_tips",
                                   "alignment_length", "dic", "iterations", "model"),
                     value = c(pick("mu"), pick("mu") / aln_len, pick("sigma"), round(dt$root.time, 4),
                               round(ci[n + 1, 1], 4), round(ci[n + 1, 2], 4), n, n_dated, aln_len,
                               round(res$dic %||% NA_real_, 3), opt$iterations, opt$model),
                     stringsAsFactors = FALSE),
          paste0(opt$stem, ".dating.tsv"))
cat(sprintf("[bactdate] %s: %d tips (%d dated), root %.1f [%.1f, %.1f]\n", opt$cluster, n, n_dated,
            dt$root.time, ci[n + 1, 1], ci[n + 1, 2]))
