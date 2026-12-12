#!/usr/bin/env Rscript
# phyloamr_traits.R - per-genome resistant/susceptible states for phyloAMR, from the CONTRACT tables.
#
# The states are the ones the report uses (docs/MARKERS.md): the laboratory phenotype where one is known
# (phenotypes_collapsed.tsv; R and I/NS count as resistant), otherwise the genotype prediction of --source
# (AMRFinderPlus interpreted by AMRrules, or RGI). This file adds no genotype -> phenotype rules of its own:
# it calls genotype_states() and resistance_calls() from assets/amrplots.
#
# Inputs : --outdir  pipeline output directory, or a directory of staged CONTRACT tables (as REPORT gets)
#          --amrplots-dir  assets/amrplots
# Output : phyloamr_traits.tsv - sample, drug, state (1 = resistant), basis (lab | predicted), source
#          phyloamr_trait_summary.tsv - drug, n, n_resistant, n_lab, pct_resistant (one row per antibiotic)
# Options: --source AMRFinderPlus|RGI (default AMRFinderPlus), --drugs comma list (default: the antibiotics the
#          report would compare, i.e. those with laboratory data; with --drugs all, every antibiotic with states),
#          --intermediate resistant|susceptible|drop (how I/NS laboratory calls are coded; default resistant)
#
# Usage: phyloamr_traits.R --outdir results [--amrplots-dir assets/amrplots] [--source AMRFinderPlus]
options(amrplots.dir = NULL)
args <- commandArgs(trailingOnly = TRUE)
opt <- list(outdir = NULL, amrplots_dir = NULL, source = "AMRFinderPlus", drugs = "", intermediate = "resistant",
            min_res = "1", max_drugs = "20", top_k_states = "5")
i <- 1
while (i <= length(args)) {
  k <- gsub("-", "_", sub("^--", "", args[i]))
  if (!k %in% names(opt)) stop("unknown option: ", args[i])
  opt[[k]] <- args[i + 1]; i <- i + 2
}
if (is.null(opt$outdir)) stop("usage: phyloamr_traits.R --outdir DIR [--amrplots-dir DIR] [--source AMRFinderPlus]")
here <- opt$amrplots_dir
if (is.null(here)) {
  self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
  here <- file.path(dirname(normalizePath(self)), "..", "assets", "amrplots")
}
options(amrplots.dir = file.path(here, "R"))
source(file.path(here, "R", "load.R"))

d <- load_outdir(opt$outdir)
ab <- read_antibiotics(file.path(here, "antibiotics.tsv"))
aliases <- read_aliases(file.path(here, "antibiotic_aliases.tsv"))
drugs <- trimws(strsplit(opt$drugs, ",")[[1]])
drugs <- drugs[nzchar(drugs)]
if (!length(drugs) || identical(drugs, "all")) {
  auto <- choose_drugs(d$phenotypes, ab, d$card_drugs, aliases, pbp_drugs = character(),
                       min_res = as.integer(opt$min_res), max_drugs = as.integer(opt$max_drugs))
  drugs <- if (identical(drugs, "all") || !length(auto)) unique(ab$antibiotic) else auto
}
states <- genotype_states(d, drugs, ab, aliases, top_k = as.integer(opt$top_k_states))
calls <- resistance_calls(states, d$phenotypes)
if (!has_rows(calls)) {
  message("no genotype states: writing empty trait tables")
  out <- data.frame(sample = character(), drug = character(), state = integer(), basis = character(), source = character())
  summ <- data.frame(drug = character(), n = integer(), n_resistant = integer(), n_lab = integer(), pct_resistant = numeric())
} else {
  src <- opt$source
  if (!src %in% unique(calls$source)) {
    src <- intersect(c("AMRFinderPlus", "RGI"), unique(calls$source))[1]
    message("source ", opt$source, " not in the calls: using ", src)
  }
  x <- dplyr::filter(calls, source == src)
  x <- switch(opt$intermediate,
              resistant   = dplyr::mutate(x, state = as.integer(call %in% c("R", "I/NS"))),
              susceptible = dplyr::mutate(x, state = as.integer(call == "R")),
              drop        = dplyr::filter(x, call != "I/NS") %>% dplyr::mutate(state = as.integer(call == "R")),
              stop("--intermediate must be resistant, susceptible or drop"))
  out <- x %>% dplyr::transmute(sample, drug, state, basis, source = src) %>% dplyr::arrange(drug, sample)
  summ <- out %>% dplyr::group_by(drug) %>%
    dplyr::summarise(n = dplyr::n(), n_resistant = sum(state == 1), n_lab = sum(basis == "lab"),
                     pct_resistant = round(100 * mean(state == 1), 2), .groups = "drop")
}
write.table(out, "phyloamr_traits.tsv", sep = "\t", quote = FALSE, row.names = FALSE, na = "")
write.table(summ, "phyloamr_trait_summary.tsv", sep = "\t", quote = FALSE, row.names = FALSE, na = "")
cat(sprintf("[phyloamr] traits: %d genomes x %d antibiotics (%s)\n",
            dplyr::n_distinct(out$sample), dplyr::n_distinct(out$drug), paste(sort(unique(out$source)), collapse = ",")))
