#!/usr/bin/env Rscript
# cf2_summary.R - medoid tree and parameter estimates from a ClonalFrame2 output JSON.
#
# ClonalFrame2 (Didelot & Falush 2007; https://github.com/xavierdidelot/ClonalFrame2) writes one JSON holding
# the MCMC: $iterations is a data frame with one row per recorded sample (likelihood, priors, rho, delta, nu,
# sum_bra_len, acceptance rates and the sampled tree as a Newick string).
#
# This script reproduces what RClonalFrame2::medoid() and print.cf2out() do (same burn-in convention and
# Kuhner-Felsenstein tree distance), without needing that package installed:
#   <stem>.medoid.nwk     the sampled tree with the smallest total distance to the other post-burn-in trees,
#                         i.e. the point estimate of the clonal genealogy used for ancestral state reconstruction
#   <stem>.cf2_params.tsv cluster, n_iterations, burnin, n_tips, and for each of rho, delta, nu, r/m
#                         (= rho x delta x nu) and sum_bra_len the posterior mean and 95 % credible interval
#
# Usage: cf2_summary.R --json out.json --cluster <id> --stem <prefix> [--burnin 0.5] [--metric KF|wRF]
suppressPackageStartupMessages({library(ape); library(phangorn); library(jsonlite)})

args <- commandArgs(trailingOnly = TRUE)
opt <- list(json = NULL, cluster = "cluster", stem = NULL, burnin = "0.5", metric = "KF")
i <- 1
while (i <= length(args)) {
  k <- sub("^--", "", args[i])
  if (!k %in% names(opt)) stop("unknown option: ", args[i])
  opt[[k]] <- args[i + 1]; i <- i + 2
}
if (is.null(opt$json) || is.null(opt$stem)) stop("usage: cf2_summary.R --json FILE --stem PREFIX [--cluster ID] [--burnin 0.5]")
burnin <- as.numeric(opt$burnin)

x <- jsonlite::fromJSON(opt$json)
it <- x$iterations
if (is.null(it) || !nrow(it)) stop("no iterations in ", opt$json)
# same convention as RClonalFrame2: iteration 1 is the starting state, burn-in is a proportion of the rest
first <- max(1, floor((nrow(it) - 1) * burnin) + 2)
keep <- first:nrow(it)
trees <- ape::read.tree(text = it$tree[keep])
if (inherits(trees, "phylo")) trees <- structure(list(trees), class = "multiPhylo")

d <- if (opt$metric == "wRF") phangorn::wRF.dist(trees, rooted = FALSE) else phangorn::KF.dist(trees, rooted = FALSE)
med <- if (length(trees) > 1) which.min(colSums(as.matrix(d))) else 1L
tree <- trees[[med]]

# Node support = clade posterior probability: the proportion of post-burn-in trees containing each clade of
# the medoid tree (ape::prop.clades on the unrooted splits). This is the support the MCMC actually provides;
# a bootstrap would resample an alignment the point estimate was not built from. Written as the tree's node
# labels, so <stem>.medoid.nwk carries them, and as a table (node = ape node index: tips first, then nodes).
n_tip <- length(tree$tip.label)
sup <- rep(NA_real_, tree$Nnode)
if (length(trees) > 1) {
  pc <- tryCatch(ape::prop.clades(tree, trees, rooted = FALSE), error = function(e) {
    message("support: ", conditionMessage(e)); NULL })
  if (!is.null(pc)) sup <- pc / length(trees)
}
tree$node.label <- ifelse(is.na(sup), "", formatC(sup, format = "f", digits = 3))
ape::write.tree(tree, file = paste0(opt$stem, ".medoid.nwk"))
write.table(data.frame(cluster = opt$cluster, node = n_tip + seq_len(tree$Nnode),
                       is_root = as.integer(seq_len(tree$Nnode) == 1L),
                       n_trees = length(trees), support = round(sup, 4), stringsAsFactors = FALSE),
            paste0(opt$stem, ".node_support.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

ci <- function(v) {
  v <- sort(v[is.finite(v)])
  if (!length(v)) return(c(NA_real_, NA_real_, NA_real_))
  c(mean(v), v[max(1, floor(length(v) * 0.025))], v[max(1, floor(length(v) * 0.975))])
}
vals <- list(rho = it$rho[keep], delta = it$delta[keep], nu = it$nu[keep],
             `r/m` = it$rho[keep] * it$delta[keep] * it$nu[keep], sum_bra_len = it$sum_bra_len[keep])
out <- do.call(rbind, lapply(names(vals), function(nm) {
  v <- ci(vals[[nm]])
  data.frame(cluster = opt$cluster, parameter = nm, mean = v[1], lower = v[2], upper = v[3],
             n_iterations = length(keep), burnin = burnin, n_tips = length(tree$tip.label),
             medoid_iteration = as.integer(keep[med]), stringsAsFactors = FALSE)
}))
write.table(out, paste0(opt$stem, ".cf2_params.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
cat(sprintf("[cf2] %s: %d tips, %d post-burn-in trees, medoid iteration %d, r/m = %.3g\n",
            opt$cluster, length(tree$tip.label), length(keep), keep[med], out$mean[out$parameter == "r/m"]))
