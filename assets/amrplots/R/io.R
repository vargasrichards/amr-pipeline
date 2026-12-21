# io.R - locate and read the CONTRACT tables of a pipeline output directory (docs/CONTRACT.md).
# Every reader returns a tibble keyed on `sample` (the requested assembly accession), or NULL when the
# file is absent. Empty cells are NA.

#' CONTRACT tables: name -> canonical path relative to params.outdir
CONTRACT_TABLES <- c(
  candidates = "discover/candidates.tsv",
  metadata = "metadata/metadata.tsv",
  phenotypes = "metadata/phenotypes_collapsed.tsv",
  qc_summary = "qc/qc_summary.tsv",
  qc_pass = "qc/qc_pass.tsv",
  amrfinder_hits = "amrfinder/amrfinder_hits.tsv",
  amrfinder_presence = "amrfinder/amrfinder_presence.tsv",
  amrfinder_class_presence = "amrfinder/amrfinder_class_presence.tsv",
  amrfinder_genome_summary = "amrfinder/amrfinder_genome_summary.tsv",
  rgi_hits = "rgi/rgi_hits.tsv",
  rgi_presence = "rgi/rgi_presence.tsv",
  rgi_class_presence = "rgi/rgi_class_presence.tsv",
  rgi_genome_summary = "rgi/rgi_genome_summary.tsv",
  genomad_elements = "genomad/genomad_elements.tsv",
  genomad_genome_summary = "genomad/genomad_genome_summary.tsv",
  amr_locations = "mge_amr/amr_locations.tsv",
  mge_clusters = "mge_clusters/mge_clusters.tsv",
  mge_cluster_summary = "mge_clusters/mge_cluster_summary.tsv",
  mge_length_bins = "mge_clusters/mge_length_bins.tsv",
  class_concordance = "compare/class_concordance.tsv",
  gene_concordance = "compare/gene_concordance.tsv",
  discordant_calls = "compare/discordant_calls.tsv",
  bvbrc_amr = "metadata/bvbrc_amr_phenotypes.tsv",
  amrrules_markers = "amrrules/amrrules_markers.tsv",
  amrrules_coverage = "amrrules/amrrules_coverage.tsv",
  amrrules_genome_summary = "amrrules/amrrules_genome_summary.tsv",
  card_drugs = "amrrules/card_drugs.tsv",
  spn_pbp_predictions = "spn_pbp/spn_pbp_predictions.tsv",
  spn_pbp_calls = "spn_pbp/spn_pbp_calls.tsv",
  sample_lineages = "lineages/sample_lineages.tsv",
  cluster_summary = "lineages/cluster_summary.tsv",
  phyloamr_clusters = "phylo/phyloamr_clusters.tsv",
  phyloamr_traits = "phylo/phyloamr_traits.tsv",
  node_support = "phylo/node_support.tsv",
  ne = "phylo/ne.tsv")

#' Find the CONTRACT tables below a directory
#'
#' The canonical path (CONTRACT layout) wins; otherwise the first file with the same basename found
#' anywhere below `outdir` (outside report/, per_genome/, raw/ and work/) is used, so a flat directory of staged
#' tables (Nextflow REPORT process) works too.
#' @param outdir pipeline output directory or directory of staged tables
#' @return named list of paths; NA for absent tables
locate_tables <- function(outdir) {
  all <- list.files(outdir, pattern = "\\.tsv$", recursive = TRUE, full.names = FALSE)
  all <- all[!grepl("(^|/)(report|per_genome|raw|work)/", all)]
  out <- lapply(names(CONTRACT_TABLES), function(nm) {
    canon <- file.path(outdir, CONTRACT_TABLES[[nm]])
    if (file.exists(canon)) return(canon)
    hit <- all[basename(all) == basename(CONTRACT_TABLES[[nm]])]
    if (length(hit)) file.path(outdir, hit[order(nchar(hit))][1]) else NA_character_
  })
  stats::setNames(out, names(CONTRACT_TABLES))
}

#' Read a TSV with every column as character ("" and "NA" become NA); NULL if the path is NA/absent
#' @param path file path
read_tsv_chr <- function(path) {
  if (is.null(path) || is.na(path) || !file.exists(path)) return(NULL)
  readr::read_tsv(path, col_types = readr::cols(.default = "c"), na = c("", "NA"), progress = FALSE,
                  show_col_types = FALSE)
}

#' Convert CONTRACT booleans ("true"/"false") to logical
#' @param x character vector
as_bool <- function(x) tolower(x) %in% c("true", "t", "1", "yes")

#' Convert listed columns to numeric (silently NA for non-numbers), skipping absent columns
#' @param df tibble; @param cols column names
num_cols <- function(df, cols) {
  if (is.null(df)) return(NULL)
  cols <- intersect(cols, names(df))
  dplyr::mutate(df, dplyr::across(dplyr::all_of(cols), ~ suppressWarnings(as.numeric(.x))))
}

#' Read genome metadata (metadata/metadata.tsv, keyed on `requested` = sample)
#' @param path metadata.tsv
#' @param fix_us_georgia apply recode_us_georgia() (optional cleaner, see metadata.R)
#' @return tibble: sample, country, iso3, year, site, plus all original columns; NULL if absent
read_metadata <- function(path, fix_us_georgia = FALSE) {
  md <- read_tsv_chr(path)
  if (is.null(md)) return(NULL)
  if (!"sample" %in% names(md)) md <- dplyr::rename(md, sample = requested)
  for (c in c("country", "collection_year", "isolation_source")) if (!c %in% names(md)) md[[c]] <- NA_character_
  md$country <- clean_missing(md$country)
  if (fix_us_georgia) md <- recode_us_georgia(md)
  md %>% dplyr::mutate(
    iso3 = suppressWarnings(countrycode::countrycode(country, "country.name", "iso3c")),
    year = suppressWarnings(as.numeric(collection_year)),
    site = classify_site(clean_missing(isolation_source))) %>%
    dplyr::relocate(sample, country, iso3, year, site)
}

#' Read laboratory phenotypes (metadata/phenotypes_collapsed.tsv: sample, antibiotic, phenotype, n_records)
#' Legacy column names (requested, resistant_phenotype) are accepted.
#' @param path file path
#' @param drop_conflict drop genome x antibiotic pairs with conflicting calls
#' @return tibble sample, antibiotic (lower case), phenotype; NULL if absent
read_phenotypes <- function(path, drop_conflict = TRUE) {
  ph <- read_tsv_chr(path)
  if (is.null(ph)) return(NULL)
  if (!"sample" %in% names(ph) && "requested" %in% names(ph)) ph <- dplyr::rename(ph, sample = requested)
  if (!"phenotype" %in% names(ph) && "resistant_phenotype" %in% names(ph)) ph <- dplyr::rename(ph, phenotype = resistant_phenotype)
  ph <- dplyr::mutate(ph, antibiotic = tolower(trimws(antibiotic))) %>% dplyr::filter(!is.na(phenotype))
  if (drop_conflict) ph <- dplyr::filter(ph, phenotype != "conflict")
  ph
}

#' Read a standardised hit table (amrfinder_hits.tsv / rgi_hits.tsv), typed
#' @param path file path
#' @param passing_only keep only rows with passes_filter == true
#' @return tibble with the CONTRACT hit columns; NULL if absent
read_hits <- function(path, passing_only = TRUE) {
  h <- read_tsv_chr(path)
  if (is.null(h)) return(NULL)
  h <- num_cols(h, c("start", "end", "identity", "coverage")) %>% dplyr::mutate(passes_filter = as_bool(passes_filter))
  if (passing_only) h <- dplyr::filter(h, passes_filter)
  h
}

#' Read a 0/1 presence matrix (sample + one column per gene or class); NULL if absent
#' @param path file path
read_presence <- function(path) {
  if (is.null(path) || is.na(path) || !file.exists(path)) return(NULL)
  m <- readr::read_tsv(path, show_col_types = FALSE, progress = FALSE,
                       col_types = readr::cols(.default = "i", sample = "c"))
  names(m)[1] <- "sample"
  m
}

#' Read qc/qc_summary.tsv, typed
#' @param path file path
read_qc_summary <- function(path) {
  q <- read_tsv_chr(path)
  if (is.null(q)) return(NULL)
  num_cols(q, c("completeness", "contamination", "n_contigs", "n50", "length", "gc", "n_fraction",
                "length_ratio", "gc_delta", "skani_ani", "skani_af"))
}

#' Read discover/candidates.tsv, typed
#' @param path file path
read_candidates <- function(path) {
  c <- read_tsv_chr(path)
  if (is.null(c)) return(NULL)
  num_cols(c, c("n_contigs", "contig_n50", "genome_length", "gc_percent", "checkm_completeness",
                "checkm_contamination")) %>% dplyr::mutate(selected = as_bool(selected))
}

#' Read genomad/genomad_elements.tsv, typed
#' @param path file path
read_genomad_elements <- function(path) {
  e <- read_tsv_chr(path)
  if (is.null(e)) return(NULL)
  num_cols(e, c("start", "end", "length", "score", "fdr", "n_genes", "n_hallmarks", "marker_enrichment"))
}

#' Read mge_amr/amr_locations.tsv, typed
#' @param path file path
read_amr_locations <- function(path) {
  l <- read_tsv_chr(path)
  if (is.null(l)) return(NULL)
  num_cols(l, c("start", "end"))
}

#' Read a compare/ table (class_concordance, gene_concordance, discordant_calls), typed
#' @param path file path
read_concordance <- function(path) {
  x <- read_tsv_chr(path)
  if (is.null(x)) return(NULL)
  num_cols(x, c("n_both", "n_rgi_only", "n_amrfinder_only", "n_neither", "n_genomes", "agreement_pct", "kappa",
                "start", "end"))
}

#' Load every CONTRACT table found below `outdir`
#' @param outdir pipeline output directory (or a flat directory of staged tables)
#' @param fix_us_georgia apply the optional "Georgia" (US state) metadata cleaner
#' @return named list: paths, metadata, phenotypes, candidates, qc, hits (list by tool), presence and
#'   class_presence (lists by tool), elements, genomad_summary, locations, class_conc, gene_conc, discordant,
#'   AMRrules / CDC PBP tables, lineages (PopPUNK), cluster_summary and gubbins (load_gubbins(); optional).
#'   Absent tables are NULL (absent tools are missing from the per-tool lists).
load_outdir <- function(outdir, fix_us_georgia = FALSE) {
  p <- locate_tables(outdir)
  tools <- c(RGI = "rgi", AMRFinderPlus = "amrfinder")
  drop_null <- function(x) Filter(Negate(is.null), x)
  list(
    paths = p,
    metadata = read_metadata(p$metadata, fix_us_georgia = fix_us_georgia),
    phenotypes = read_phenotypes(p$phenotypes),
    candidates = read_candidates(p$candidates),
    qc = read_qc_summary(p$qc_summary),
    hits = drop_null(lapply(tools, function(t) read_hits(p[[paste0(t, "_hits")]]))),
    presence = drop_null(lapply(tools, function(t) read_presence(p[[paste0(t, "_presence")]]))),
    class_presence = drop_null(lapply(tools, function(t) read_presence(p[[paste0(t, "_class_presence")]]))),
    elements = read_genomad_elements(p$genomad_elements),
    genomad_summary = read_tsv_chr(p$genomad_genome_summary),
    locations = read_amr_locations(p$amr_locations),
    mge_clusters = read_mge_clusters(p$mge_clusters),
    mge_cluster_summary = read_mge_cluster_summary(p$mge_cluster_summary),
    mge_length_bins = read_mge_length_bins(p$mge_length_bins),
    class_conc = read_concordance(p$class_concordance),
    gene_conc = read_concordance(p$gene_concordance),
    discordant = read_concordance(p$discordant_calls),
    bvbrc_amr = read_tsv_chr(p$bvbrc_amr),
    amrrules_markers = read_tsv_chr(p$amrrules_markers),
    amrrules_coverage = read_tsv_chr(p$amrrules_coverage),
    amrrules_genome_summary = read_tsv_chr(p$amrrules_genome_summary),
    card_drugs = read_tsv_chr(p$card_drugs),
    spn_pbp_predictions = read_tsv_chr(p$spn_pbp_predictions),
    spn_pbp_calls = read_tsv_chr(p$spn_pbp_calls),
    lineages = read_sample_lineages(p$sample_lineages),
    cluster_summary = read_cluster_summary(p$cluster_summary),
    phyloamr_clusters = read_phyloamr_clusters(p$phyloamr_clusters),
    phyloamr_traits = read_tsv_chr(p$phyloamr_traits),
    node_support = num_cols(read_tsv_chr(p$node_support) %||% NULL, c("node", "support", "n_trees")),
    ne = num_cols(read_tsv_chr(p$ne) %||% NULL, c("time", "ne", "lower", "upper", "tau", "res", "n_tips")),
    trees = load_trees(outdir),
    gubbins = load_gubbins(outdir))
}

#' Genome universe of one tool: samples of its presence matrix, else of its hits
#' @param d load_outdir() result; @param tool "RGI" or "AMRFinderPlus"
#' @return character vector of samples
tool_universe <- function(d, tool) {
  if (!is.null(d$presence[[tool]])) return(d$presence[[tool]]$sample)
  if (!is.null(d$class_presence[[tool]])) return(d$class_presence[[tool]]$sample)
  if (!is.null(d$hits[[tool]])) return(unique(d$hits[[tool]]$sample))
  character()
}
