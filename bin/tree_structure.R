#!/usr/bin/env Rscript
# tree_structure.R - population structure within one lineage, from its BactDating tree, by two methods.
#
# treestructure (Volz et al. 2020, Syst Biol 69:884) partitions a time-scaled tree by contrasting the
# ordering of node heights between clades against a Kingman coalescent null, and reports a whole-tree
# false discovery rate: it answers whether there is any structure at all, and where.  cod (coalescent
# odds; Volz, https://github.com/emvolz/cod) fits a GMRF to the coalescent odds along the tree, so each
# branch carries an estimate of how fast lineages coalesce there, and cuts clusters where those odds
# change sharply.  The two answer different questions - one tests, the other describes and always
# returns a cut - so both are written and their agreement is reported as an adjusted Rand index.
#
# Both methods read coalescent rates off branch durations in years, so they are only meaningful on a
# dated tree whose dating is itself sound; a lineage with no temporal signal gives structure that
# reflects the dating error rather than the population.  Run DiagnoDating (or inspect dating.tsv)
# before trusting these clusters.
#
# Inputs : --tree <cluster>.dated.nwk, --cluster, --stem
# Outputs: <stem>.structure.tsv          (cluster, method, sample, structure_cluster, partition, psi)
#          <stem>.structure_summary.tsv  (one row per cluster: cluster counts, test statistics, ARI)
# Usage  : tree_structure.R --tree PP39.dated.nwk --cluster PP39 --stem PP39
#
# A lineage with fewer than --min-tips tips is skipped (exit 0, no file): neither method can separate
# coalescent patterns from noise over a handful of events.  A method whose package is not installed is
# skipped with a message, and the other still runs.

suppressWarnings(suppressMessages({ library(ape) }))

args <- commandArgs(trailingOnly = TRUE)
opt <- list(tree = NULL, cluster = "", stem = "structure", methods = "treestructure,cod",
            fdr = 0.05, min_clade = 5, min_tips = 15, cod_method = "ls", cod_threshold = 0,
            ncpu = 1, seed = 42)
i <- 1
while (i <= length(args)) {
  k <- gsub("-", "_", sub("^--", "", args[i]))
  if (k %in% c("fdr", "min_clade", "min_tips", "cod_threshold", "ncpu", "seed")) {
    opt[[k]] <- as.numeric(args[i + 1])
  } else opt[[k]] <- args[i + 1]
  i <- i + 2
}
stopifnot(!is.null(opt$tree), file.exists(opt$tree))
methods <- trimws(strsplit(opt$methods, ",")[[1]])

tr <- ape::read.tree(opt$tree)
# node labels on a BactDating tree are clade support, which trestruct() would read as node support
# values and silently use to veto splits; drop them and test every node
tr$node.label <- NULL
n <- length(tr$tip.label)
if (n < opt$min_tips) {
  message(sprintf("skip structure %s: %d tips (< --min-tips %d)", opt$cluster, n, opt$min_tips))
  quit(status = 0)
}
if (!ape::is.rooted(tr)) { message("skip structure ", opt$cluster, ": tree is not rooted"); quit(status = 0) }

#' Run an expression with anything it prints discarded: cod writes its CH-index scan straight to
#' stdout and stderr rather than through message(), which would otherwise fill the task log
quiet <- function(expr) {
  val <- NULL
  utils::capture.output(type = "message",
    invisible(utils::capture.output(type = "output", suppressMessages(val <- expr))))
  val
}

#' Adjusted Rand index between two partitions of the same tips (chance-corrected agreement)
adjusted_rand <- function(a, b) {
  ok <- !is.na(a) & !is.na(b); a <- a[ok]; b <- b[ok]
  if (length(a) < 2) return(NA_real_)
  tab <- table(a, b); ch2 <- function(x) sum(choose(x, 2))
  idx <- ch2(as.vector(tab)); ea <- ch2(rowSums(tab)); eb <- ch2(colSums(tab)); nn <- ch2(sum(tab))
  expected <- ea * eb / nn; maximum <- (ea + eb) / 2
  if (isTRUE(all.equal(maximum, expected))) return(NA_real_)
  (idx - expected) / (maximum - expected)
}

rows <- list()
sm <- list(cluster = opt$cluster, n_tips = n, methods = "",
           ts_clusters = NA_integer_, ts_global_p = NA_real_, ts_fdr = opt$fdr,
           ts_min_clade = opt$min_clade, cod_clusters = NA_integer_, cod_neff = NA_real_,
           cod_ch = NA_real_, cod_method = "", ari = NA_real_)
ts_tips <- cod_tips <- NULL

if ("treestructure" %in% methods) {
  if (!requireNamespace("treestructure", quietly = TRUE)) {
    message("skip treestructure ", opt$cluster, ": the package is not installed")
  } else {
    set.seed(opt$seed)
    fit <- try(treestructure::trestruct(tr, fdr = opt$fdr, minCladeSize = as.integer(opt$min_clade),
                                        ncpu = max(1L, as.integer(opt$ncpu)), verbosity = 0),
               silent = TRUE)
    if (inherits(fit, "try-error")) {
      message("note: treestructure failed for ", opt$cluster, ": ",
              conditionMessage(attr(fit, "condition")))
    } else {
      d <- as.data.frame(fit)
      names(d)[names(d) == "taxon"] <- "sample"
      ts_tips <- stats::setNames(d$cluster, d$sample)
      rows[[length(rows) + 1]] <- data.frame(
        cluster = opt$cluster, method = "treestructure", sample = d$sample,
        structure_cluster = d$cluster, partition = d$partition, psi = NA_real_,
        stringsAsFactors = FALSE)
      sm$ts_clusters <- length(unique(d$cluster))
      gp <- try(as.numeric(fit$global.test$p.value), silent = TRUE)
      sm$ts_global_p <- if (inherits(gp, "try-error") || !length(gp)) NA_real_ else gp[1]
      sm$methods <- paste(c(sm$methods, "treestructure")[nzchar(c(sm$methods, "treestructure"))],
                          collapse = ";")
    }
  }
}

if ("cod" %in% methods) {
  if (!requireNamespace("cod", quietly = TRUE)) {
    message("skip cod ", opt$cluster, ": the package is not installed")
  } else {
    set.seed(opt$seed)
    fit <- try(if (opt$cod_method == "ml") cod::codml(tr)
               else cod::codls(tr, ncpu = max(1L, as.integer(opt$ncpu))), silent = TRUE)
    if (inherits(fit, "try-error")) {
      message("note: cod failed for ", opt$cluster, ": ", conditionMessage(attr(fit, "condition")))
    } else {
      clth <- if (opt$cod_threshold > 0) opt$cod_threshold else NULL   # NULL = chosen by the CH index
      cl <- quiet(cod::computeclusters(fit, clth = clth))
      # it reports internal nodes too, and can repeat a tip row verbatim
      tips <- cl[!is.na(cl$tip) & as.logical(cl$tip), c("tip.label", "clusterid", "psi")]
      tips <- tips[!duplicated(tips$tip.label), , drop = FALSE]
      cod_tips <- stats::setNames(tips$clusterid, tips$tip.label)
      rows[[length(rows) + 1]] <- data.frame(
        cluster = opt$cluster, method = "cod", sample = tips$tip.label,
        structure_cluster = tips$clusterid, partition = NA_integer_, psi = signif(tips$psi, 6),
        stringsAsFactors = FALSE)
      sm$cod_clusters <- length(unique(tips$clusterid))
      sm$cod_method <- opt$cod_method
      sm$cod_neff <- tryCatch(cod::neffextant(fit), error = function(e) NA_real_)
      sm$cod_ch <- tryCatch(quiet(cod::chindex(cl)), error = function(e) NA_real_)
      sm$methods <- paste(c(sm$methods, "cod")[nzchar(c(sm$methods, "cod"))], collapse = ";")
    }
  }
}

if (!length(rows)) { message("skip structure ", opt$cluster, ": no method produced a result"); quit(status = 0) }

if (!is.null(ts_tips) && !is.null(cod_tips)) {
  common <- intersect(names(ts_tips), names(cod_tips))
  sm$ari <- adjusted_rand(ts_tips[common], cod_tips[common])
}

out <- do.call(rbind, rows)
write.table(out, paste0(opt$stem, ".structure.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "")
smd <- as.data.frame(sm, stringsAsFactors = FALSE)
for (k in c("ts_global_p", "cod_neff", "cod_ch", "ari")) smd[[k]] <- signif(smd[[k]], 6)
write.table(smd, paste0(opt$stem, ".structure_summary.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "")
cat(sprintf("[structure] %s: %d tips, treestructure %s clusters (global P %s), cod %s clusters (Ne extant %s), ARI %s\n",
            opt$cluster, n, ifelse(is.na(sm$ts_clusters), "-", sm$ts_clusters),
            ifelse(is.na(sm$ts_global_p), "-", signif(sm$ts_global_p, 3)),
            ifelse(is.na(sm$cod_clusters), "-", sm$cod_clusters),
            ifelse(is.na(sm$cod_neff), "-", signif(sm$cod_neff, 3)),
            ifelse(is.na(sm$ari), "-", signif(sm$ari, 3))))
