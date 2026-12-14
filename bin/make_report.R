#!/usr/bin/env Rscript
# make_report.R - figures, tables and an index for a bacterial-amr-genomes output directory.
#
# Inputs : the CONTRACT tables (docs/CONTRACT.md) below --outdir, in the CONTRACT layout or flat
#          (any subset; every figure whose inputs are absent or too small is skipped with a message):
#          discover/candidates.tsv, qc/qc_summary.tsv, metadata/metadata.tsv, metadata/phenotypes_collapsed.tsv,
#          {amrfinder,rgi}/*_hits.tsv, *_presence.tsv, *_class_presence.tsv, genomad/genomad_elements.tsv,
#          genomad/genomad_genome_summary.tsv, mge_amr/amr_locations.tsv, compare/*.tsv
#          metadata/bvbrc_amr_phenotypes.tsv, amrrules/{amrrules_markers,amrrules_coverage,card_drugs}.tsv,
#          spn_pbp/{spn_pbp_predictions,spn_pbp_calls}.tsv, plus assets/amrplots/antibiotics.tsv and
#          assets/amrplots/antibiotic_aliases.tsv. Genotype states: docs/MARKERS.md.
#          Optional population tables: lineages/{sample_lineages,cluster_summary}.tsv (PopPUNK) and
#          gubbins/<cluster>/<cluster>.{per_branch_statistics.csv,recombination_predictions.gff} (Gubbins).
# Outputs: <report-dir>/figures/<name>.png (300 dpi) + .pdf (cairo), <report-dir>/tables/<name>.tsv,
#          <report-dir>/report_index.md listing every figure (written or skipped) and table.
# Usage  : make_report.R --outdir results [--report-dir results/report] [--species "Streptococcus pneumoniae"]
#          [--amrplots-dir assets/amrplots] [--min-n 10] [--bin-years 5] ...
#          make_report.R --help

#' Option table: flag, default, help (defaults mirror report_defaults() in R/report.R)
OPTIONS <- list(
  list("outdir", NULL, "pipeline output directory, or a directory of staged CONTRACT tables (required)"),
  list("report-dir", NULL, "output directory (default <outdir>/report)"),
  list("species", NULL, "species name shown in the report (default: most common in qc_summary)"),
  list("amrplots-dir", NULL, "amrplots module directory (default <script dir>/../assets/amrplots)"),
  list("min-n", 10, "minimum genomes or tested isolates per country x year-bin cell"),
  list("bin-years", 5, "width of collection-year bins"),
  list("min-year", 1990, "drop genomes collected before this year from time trends"),
  list("min-res", 5, "minimum lab-resistant isolates per cell (and per antibiotic in default mode)"),
  list("min-genomes-map", 20, "minimum genomes for a country to be coloured on maps"),
  list("min-tested-map", 10, "minimum tested isolates for a country on the phenotype map"),
  list("top-genes", 30, "genes shown per tool in amr_genes"),
  list("top-discordant", 20, "genes shown in the concordance gene panel"),
  list("top-k-states", 5, "markers kept as separate genotype states per antibiotic"),
  list("max-countries", 12, "countries shown in trend_by_country and resistant_states"),
  list("map-classes", 6, "drug classes mapped per tool"),
  list("max-track-genomes", 6, "single-chromosome genomes drawn in mge_replicons"),
  list("top-lineages", 20, "PopPUNK lineages shown in the lineages figure"),
  list("top-mge-clusters", 25, "MGE clusters (PTUs / vOTUs) shown in the mge_clusters figure"),
  list("max-call-drugs", 12, "antibiotics shown in isolates_resistance"),
  list("min-completeness", 90, "completeness threshold drawn in qc_overview"),
  list("max-contamination", 5, "contamination threshold drawn in qc_overview"),
  list("fix-us-georgia", "false", "recode BV-BRC 'Georgia' that means the US state to USA (true/false)"),
  list("area-group", "lineage", "composition_area grouping: lineage | mlst | serotype"),
  list("area-location", "", "composition_area country (default: the one with most isolates)"),
  list("area-palette", "Sunset2", "composition_area PNWColors palette"),
  list("area-top", 10, "composition_area groups shown; the rest are collapsed into Other"),
  list("time-drugs", "", "lineage_dynamics antibiotics, comma separated (default: up to --time-max-drugs that vary)"),
  list("time-min-n", 3, "lineage_dynamics minimum isolates in a group x year bin cell"),
  list("time-max-drugs", 4, "lineage_dynamics antibiotics chosen automatically"),
  list("muller-drug", "", "lineage_dynamics Muller panel antibiotic (default: most isolates in spread clades)"),
  list("muller-location", "", "lineage_dynamics Muller panel country (default: every location)"),
  list("muller-bin-years", 0, "lineage_dynamics Muller panel year-bin width (0 = max(--bin-years, 5))"),
  list("tree-cluster", "", "lineage_dynamics tree panel lineage (default: the largest in the Muller panel)"),
  list("tree-top", 6, "lineage_trees: lineages drawn, largest first"),
  list("tree-min-tips", 10, "lineage_trees: smallest tree drawn"),
  list("tree-drugs", "", "tree panels: antibiotics in the S/R columns, comma separated (default: up to --tree-max-drugs that vary)"),
  list("tree-max-drugs", 8, "tree panels: S/R columns chosen automatically"),
  list("tree-classes", "true", "tree panels: draw the drug-class burden bar beside each tip"),
  list("tree-origin", "true", "tree panels: draw the origin column (mutation / acquisition) beside each tip"),
  list("tree-origin-drug", "", "tree panels: antibiotic the origin column is for (default: the Muller panel's)"),
  list("origin-top-classes", 14, "resistance_origins: drug classes drawn, most genomes first"))

#' Print usage and exit
usage <- function(status = 0) {
  cat("Usage: make_report.R --outdir DIR [options]\n\nOptions (--name value or --name=value):\n")
  for (o in OPTIONS) cat(sprintf("  --%-20s %s%s\n", o[[1]], o[[3]], if (is.null(o[[2]])) "" else sprintf(" [%s]", o[[2]])))
  cat("  --help                 show this help\n")
  quit(status = status, save = "no")
}

#' Parse --name value / --name=value arguments against OPTIONS
#' @param args character vector (commandArgs(trailingOnly = TRUE))
#' @return named list of option values (defaults filled in)
parse_args <- function(args) {
  if (any(args %in% c("-h", "--help"))) usage(0)
  out <- stats::setNames(lapply(OPTIONS, `[[`, 2), vapply(OPTIONS, `[[`, "", 1))
  i <- 1
  while (i <= length(args)) {
    a <- args[i]
    if (!startsWith(a, "--")) stop("unexpected argument: ", a)
    kv <- strsplit(sub("^--", "", a), "=", fixed = TRUE)[[1]]
    key <- kv[1]
    if (!key %in% names(out)) stop("unknown option --", key, " (see --help)")
    if (length(kv) > 1) { val <- paste(kv[-1], collapse = "=") } else { i <- i + 1; val <- args[i] }
    out[[key]] <- val
    i <- i + 1
  }
  if (is.null(out$outdir)) { message("--outdir is required"); usage(1) }
  out
}

#' Directory of this script (works with Rscript and when symlinked by Nextflow)
script_dir <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
}

main <- function() {
  a <- parse_args(commandArgs(trailingOnly = TRUE))
  here <- script_dir()
  amrplots <- a$`amrplots-dir` %||% file.path(here, "..", "assets", "amrplots")
  if (!dir.exists(amrplots)) stop("amrplots directory not found: ", amrplots)
  options(amrplots.dir = file.path(normalizePath(amrplots), "R"))
  source(file.path(getOption("amrplots.dir"), "load.R"))
  num <- function(x) as.numeric(x)
  # comma-separated flag -> character vector (empty / absent -> NULL, i.e. the report's own default)
  csv_list <- function(x) { v <- trimws(unlist(strsplit(x %||% "", ","))); if (length(v <- v[nzchar(v)])) v else NULL }
  if (!is.null(a$species) && !nzchar(trimws(a$species))) a$species <- NULL
  opts <- list(
    species = a$species, min_n = num(a$`min-n`), bin_years = num(a$`bin-years`), min_year = num(a$`min-year`),
    min_res = num(a$`min-res`), min_genomes_map = num(a$`min-genomes-map`), min_tested_map = num(a$`min-tested-map`),
    top_genes = num(a$`top-genes`), top_discordant = num(a$`top-discordant`), top_k_states = num(a$`top-k-states`),
    max_countries = num(a$`max-countries`), map_classes = num(a$`map-classes`),
    max_track_genomes = num(a$`max-track-genomes`), top_lineages = num(a$`top-lineages`), top_mge_clusters = num(a$`top-mge-clusters`),
    max_call_drugs = num(a$`max-call-drugs`), min_completeness = num(a$`min-completeness`),
    max_contamination = num(a$`max-contamination`), fix_us_georgia = tolower(a$`fix-us-georgia`) %in% c("true", "1", "yes"),
    area_group = a$`area-group`, area_location = a$`area-location`, area_palette = a$`area-palette`,
    area_top = num(a$`area-top`), time_drugs = csv_list(a$`time-drugs`), time_min_n = num(a$`time-min-n`),
    time_max_drugs = num(a$`time-max-drugs`), muller_drug = a$`muller-drug`, muller_location = a$`muller-location`,
    muller_bin_years = num(a$`muller-bin-years`), tree_cluster = a$`tree-cluster`, tree_top = num(a$`tree-top`),
    tree_min_tips = num(a$`tree-min-tips`), tree_drugs = csv_list(a$`tree-drugs`),
    tree_max_drugs = num(a$`tree-max-drugs`),
    tree_classes = tolower(a$`tree-classes`) %in% c("true", "1", "yes"),
    tree_origin = tolower(a$`tree-origin`) %in% c("true", "1", "yes"),
    tree_origin_drug = a$`tree-origin-drug`,
    origin_top_classes = num(a$`origin-top-classes`))
  report_dir <- a$`report-dir` %||% file.path(a$outdir, "report")
  ctx <- run_report(a$outdir, report_dir, amrplots, opts)
  w <- ctx$figures$status == "written"
  message(sprintf("report: %d figures written, %d skipped/failed, %d tables -> %s",
                  sum(w), sum(!w), nrow(ctx$tables), normalizePath(report_dir)))
}

`%||%` <- function(a, b) if (is.null(a)) b else a
if (sys.nframe() == 0L) main()
