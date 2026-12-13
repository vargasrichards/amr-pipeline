#!/usr/bin/env Rscript
# ne_history.R - effective population size through time for one lineage, from its BactDating tree.
#
# mlesky (Volz & Didelot 2020) fits a maximum-likelihood skygrid: Ne is a piecewise-constant function of
# calendar time on `res` grid points, smoothed by a precision parameter tau that is chosen by
# cross-validation unless one is given.  The input is the dated tree of one PopPUNK lineage
# (<cluster>.dated.nwk, modules/phylo.nf BACTDATE); sample times come from the tree itself (root date +
# distance from the root), so the time axis is the same calendar axis the dated tree is drawn on.
#
# Inputs : --tree <cluster>.dated.nwk, --dates <cluster>.node_dates.tsv (root date), --cluster, --stem
# Outputs: <stem>.ne.tsv  (cluster, time, ne, lower, upper, tau, res, n_tips, boot)
# Usage  : ne_history.R --tree PP39.dated.nwk --dates PP39.node_dates.tsv --cluster PP39 --stem PP39
#
# A lineage with fewer than --min-tips tips is skipped (exit 0, no file): a skygrid over a handful of
# coalescent events is noise.  --boot 0 writes the point estimate without an interval.

suppressWarnings(suppressMessages({ library(ape) }))
`%||%` <- function(a, b) if (is.null(a)) b else a

args <- commandArgs(trailingOnly = TRUE)
opt <- list(tree = NULL, dates = NULL, cluster = "", stem = "ne", res = 0, tau = 0, boot = 100,
            min_tips = 15, ncpu = 1, seed = 42)
i <- 1
while (i <= length(args)) {
  k <- sub("^--", "", args[i]); k <- gsub("-", "_", k)
  if (k %in% c("res", "tau", "boot", "min_tips", "ncpu", "seed")) opt[[k]] <- as.numeric(args[i + 1])
  else opt[[k]] <- args[i + 1]
  i <- i + 2
}
stopifnot(!is.null(opt$tree), file.exists(opt$tree))

if (!requireNamespace("mlesky", quietly = TRUE)) {
  message("skip Ne history ", opt$cluster, ": mlesky is not installed"); quit(status = 0)
}
tr <- ape::read.tree(opt$tree)
n <- length(tr$tip.label)
if (n < opt$min_tips) {
  message(sprintf("skip Ne history %s: %d tips (< --min-tips %d)", opt$cluster, n, opt$min_tips))
  quit(status = 0)
}

# the dated tree's branch lengths are years: tip time = root date + distance from the root
root <- NA_real_
if (!is.null(opt$dates) && file.exists(opt$dates)) {
  d <- utils::read.delim(opt$dates, stringsAsFactors = FALSE)
  # ape numbers the root n + 1 in a tree it has just read, and date_tree.R writes the table in that
  # numbering (node_map()), so the root's date is the row with node == n + 1
  if (all(c("node", "date") %in% names(d))) root <- as.numeric(d$date[d$node == n + 1][1])
}
if (!is.finite(root)) { message("skip Ne history ", opt$cluster, ": no root date"); quit(status = 0) }
st <- (root + ape::node.depth.edgelength(tr))[seq_len(n)]
names(st) <- tr$tip.label

res <- if (opt$res > 0) as.integer(opt$res) else as.integer(mlesky::suggest_res(tr))
res <- max(2L, min(res, n - 1L))
tau <- if (opt$tau > 0) opt$tau else NULL            # NULL = chosen by cross-validation
set.seed(opt$seed)
fit <- try(mlesky::mlskygrid(tr, sampleTimes = st, res = res, tau = tau, tau_lower = 1e-2, tau_upper = 1e5,
                             ncpu = max(1, as.integer(opt$ncpu)), quiet = TRUE), silent = TRUE)
if (inherits(fit, "try-error")) {
  message("skip Ne history ", opt$cluster, ": mlskygrid failed: ", conditionMessage(attr(fit, "condition")))
  quit(status = 0)
}
lo <- hi <- rep(NA_real_, length(fit$ne))
nboot <- as.integer(opt$boot)
if (nboot > 0) {
  set.seed(opt$seed)
  pb <- try(mlesky::parboot(fit, nrep = nboot, ncpu = max(1, as.integer(opt$ncpu))), silent = TRUE)
  if (inherits(pb, "try-error")) {
    message("note: parametric bootstrap failed for ", opt$cluster, "; writing the point estimate")
    nboot <- 0L
  } else { lo <- pb$ne_ci[, "nelb"]; hi <- pb$ne_ci[, "neub"] }
}
out <- data.frame(cluster = opt$cluster, time = round(fit$time, 4), ne = signif(fit$ne, 6),
                  lower = signif(lo, 6), upper = signif(hi, 6), tau = signif(fit$tau, 6), res = res,
                  n_tips = n, boot = nboot, stringsAsFactors = FALSE)
write.table(out, paste0(opt$stem, ".ne.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
cat(sprintf("[mlesky] %s: %d tips, res %d, tau %.3g, Ne %.3g (%.0f) -> %.3g (%.0f)\n", opt$cluster, n, res,
            fit$tau, fit$ne[1], fit$time[1], utils::tail(fit$ne, 1), utils::tail(fit$time, 1)))
