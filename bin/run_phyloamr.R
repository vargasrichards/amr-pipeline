#!/usr/bin/env Rscript
# run_phyloamr.R - phylogenetically-informed analysis of resistance on one lineage tree, using phyloAMR
# (Gontjes et al. 2025, J Infect Dis, jiaf478; https://github.com/kylegontjes/phyloAMR).
#
# For every antibiotic with enough variation among the tips, corHMM's ancestral state reconstruction is run on
# the tree (phyloAMR::asr), and its output is turned into transition statistics (asr_transition_analysis) and
# into episodes of emergence and spread (asr_cluster_detection + asr_cluster_analysis).
#
# Inputs : --tree    Newick tree of one cluster (tips = sample ids), e.g. the ClonalFrame2 medoid tree
#          --traits  TSV with sample, drug, state (0/1; other columns ignored), e.g. phyloamr_traits.tsv
#          --cluster cluster id written into every output row
# Outputs (prefixed with --stem):
#          .phyloamr_states.tsv       one row per drug x node: parent/child states and the transition label
#          .phyloamr_transitions.tsv  one row per drug: tips, resistant tips, gains, losses, model and rates
#          .phyloamr_clusters.tsv     one row per drug x tip: phylogenetic cluster or singleton call
#          .phyloamr_cluster_stats.tsv one row per drug: number and size of clusters and singletons
#          .phyloamr.log              corHMM output and per-drug messages
# Drugs with fewer than --min-state tips in either state, or trees with fewer than --min-tips tips, are skipped
# (reported in the log and as a row with status != "ok" in the transitions table).
#
# Usage: run_phyloamr.R --tree t.nwk --traits traits.tsv --cluster GPSC1 --stem GPSC1 [--model ER] [--node-states joint]
suppressPackageStartupMessages({library(ape); library(phyloAMR); library(dplyr)})

args <- commandArgs(trailingOnly = TRUE)
opt <- list(tree = NULL, traits = NULL, cluster = "cluster", stem = NULL, model = "ER", node_states = "joint",
            min_tips = "10", min_state = "2", confidence = "0.5", drugs = "")
i <- 1
while (i <= length(args)) {
  k <- gsub("-", "_", sub("^--", "", args[i]))
  if (!k %in% names(opt)) stop("unknown option: ", args[i])
  opt[[k]] <- args[i + 1]; i <- i + 2
}
if (is.null(opt$tree) || is.null(opt$traits) || is.null(opt$stem))
  stop("usage: run_phyloamr.R --tree FILE --traits FILE --stem PREFIX [--cluster ID] [--model ER|ARD|MF]")
min_tips <- as.integer(opt$min_tips); min_state <- as.integer(opt$min_state)

write_tsv <- function(df, path) write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")

tr <- ape::read.tree(opt$tree)
if (!ape::is.rooted(tr)) tr <- phytools::midpoint.root(tr)      # corHMM needs a rooted tree
tr <- ape::multi2di(tr)                                          # and a binary one
traits <- utils::read.delim(opt$traits, colClasses = "character")
stopifnot(all(c("sample", "drug", "state") %in% names(traits)))
traits$state <- suppressWarnings(as.integer(traits$state))
want <- trimws(strsplit(opt$drugs, ",")[[1]])
if (length(want) && any(nzchar(want))) traits <- traits[traits$drug %in% want, , drop = FALSE]

states <- list(); transitions <- list(); clusters <- list(); cluster_stats <- list()
row_status <- function(drug, status, n_tips = NA, n_res = NA)
  data.frame(cluster = opt$cluster, drug = drug, status = status, n_tips = n_tips, n_resistant = n_res,
             stringsAsFactors = FALSE)

if (length(tr$tip.label) < min_tips) {
  message(sprintf("skip cluster %s: %d tips < --min-tips %d", opt$cluster, length(tr$tip.label), min_tips))
  transitions[[1]] <- row_status(NA_character_, sprintf("skipped_n<%d", min_tips), length(tr$tip.label))
} else for (drug in sort(unique(traits$drug))) {
  df <- traits[traits$drug == drug & traits$sample %in% tr$tip.label, c("sample", "state")]
  df <- df[!duplicated(df$sample) & !is.na(df$state), ]
  miss <- setdiff(tr$tip.label, df$sample)
  if (length(miss)) {
    message(sprintf("skip %s: %d of %d tips have no state", drug, length(miss), length(tr$tip.label)))
    transitions[[length(transitions) + 1]] <- row_status(drug, "skipped_missing_states", length(tr$tip.label))
    next
  }
  n_res <- sum(df$state == 1)
  if (min(n_res, nrow(df) - n_res) < min_state) {
    message(sprintf("skip %s: %d resistant / %d susceptible tips (< --min-state %d)", drug, n_res, nrow(df) - n_res, min_state))
    transitions[[length(transitions) + 1]] <- row_status(drug, "skipped_invariant", nrow(df), n_res)
    next
  }
  res <- try({
    a <- phyloAMR::asr(df = df, tr = tr, tip_name_variable = "sample", trait = "state", model = opt$model,
                       node_states = opt$node_states,
                       confidence_threshold = if (opt$node_states == "marginal") as.numeric(opt$confidence) else NULL)
    ta <- phyloAMR::asr_transition_analysis(a$parent_child_df, node_states = opt$node_states)
    cd <- phyloAMR::asr_cluster_detection(df = df, tr = tr, tip_name_variable = "sample", patient_id = NULL,
                                          parent_child_df = a$parent_child_df, node_states = opt$node_states,
                                          confidence = if (opt$node_states == "marginal") as.numeric(opt$confidence) else NULL,
                                          simplify_faux_clusters = FALSE, simplify_revertant = TRUE,
                                          collapse_cluster = TRUE)
    ca <- phyloAMR::asr_cluster_analysis(cd)
    list(a = a, ta = ta, cd = cd, ca = ca)
  }, silent = TRUE)
  if (inherits(res, "try-error")) {
    message(sprintf("skip %s: phyloAMR error: %s", drug, trimws(as.character(res))))
    transitions[[length(transitions) + 1]] <- row_status(drug, "error", nrow(df), n_res)
    next
  }
  pc <- res$a$parent_child_df
  states[[drug]] <- data.frame(cluster = opt$cluster, drug = drug, pc, stringsAsFactors = FALSE)
  transitions[[length(transitions) + 1]] <- data.frame(
    cluster = opt$cluster, drug = drug, status = "ok", n_tips = nrow(df), n_resistant = n_res,
    model = res$a$corHMM_model_statistics$model %||% opt$model,
    loglik = res$a$corHMM_output$loglik, aic = res$a$corHMM_output$AIC,
    as.data.frame(res$ta), stringsAsFactors = FALSE)
  clusters[[drug]] <- data.frame(cluster = opt$cluster, drug = drug, res$cd, stringsAsFactors = FALSE)
  cluster_stats[[length(cluster_stats) + 1]] <- data.frame(cluster = opt$cluster, drug = drug,
                                                           as.data.frame(res$ca), stringsAsFactors = FALSE)
  message(sprintf("ok %s: %d tips (%d resistant)", drug, nrow(df), n_res))
}

# phyloAMR types a summary column by its content (e.g. cluster_size_range is 1 for one cluster and "1-2" for
# two), so the same column can be numeric for one antibiotic and character for another: bind as character,
# which is what the TSV holds anyway, rather than losing the whole cluster to a bind_rows type clash.
bind <- function(l) {
  if (!length(l)) return(data.frame())
  dplyr::bind_rows(lapply(l, function(x) {
    x <- as.data.frame(x, stringsAsFactors = FALSE)
    x[] <- lapply(x, function(col) if (is.list(col)) vapply(col, function(v) paste(v, collapse = ";"), "") else as.character(col))
    x
  }))
}
write_tsv(bind(states), paste0(opt$stem, ".phyloamr_states.tsv"))
write_tsv(bind(transitions), paste0(opt$stem, ".phyloamr_transitions.tsv"))
write_tsv(bind(clusters), paste0(opt$stem, ".phyloamr_clusters.tsv"))
write_tsv(bind(cluster_stats), paste0(opt$stem, ".phyloamr_cluster_stats.tsv"))
cat(sprintf("[phyloamr] %s: %d drugs analysed, %d skipped\n", opt$cluster, length(states),
            length(transitions) - length(states)))
