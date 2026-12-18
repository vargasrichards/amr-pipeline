# report.R - build the whole report from a pipeline output directory:
#   <report_dir>/figures/<name>.png + .pdf, <report_dir>/tables/<name>.tsv, <report_dir>/report_index.md.
# Figure descriptions live in report_index.md, never inside the figures (house style).

#' Default report options (thresholds; names match the bin/make_report.R flags)
#' @return named list
report_defaults <- function() list(
  species = NULL, min_n = 10, bin_years = 5, min_year = 1990, min_res = 5, min_genomes_map = 20,
  min_tested_map = 10, top_genes = 30, top_discordant = 20, top_k_states = 5, max_countries = 12,
  map_classes = 6, max_track_genomes = 6, top_lineages = 20, top_mge_clusters = 25, max_call_drugs = 12, fix_us_georgia = FALSE,
  min_completeness = 90, max_contamination = 5,
  area_group = "lineage", area_location = "", area_palette = "Sunset2", area_top = 10,
  time_drugs = NULL, time_min_n = 3, time_max_drugs = 4, muller_drug = "", muller_location = "",
  muller_bin_years = 0, tree_cluster = "", tree_top = 6, tree_min_tips = 10,
  tree_drugs = NULL, tree_max_drugs = 8, tree_classes = TRUE, tree_origin = TRUE, tree_origin_drug = "",
  origin_top_classes = 14)

#' New report context (records written figures and tables for the index)
#' @param report_dir output directory
new_report <- function(report_dir) {
  ctx <- new.env()
  ctx$dir <- report_dir
  ctx$figures <- tibble::tibble(name = character(), status = character(), description = character(), files = character())
  ctx$tables <- tibble::tibble(name = character(), description = character(), rows = integer())
  dir.create(file.path(report_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(report_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
  ctx
}

#' Build a figure safely, save it (PNG + PDF) and record it; NULL or an error records a skip
#' @param ctx new_report() context; @param name file stem; @param expr expression returning ggplot/patchwork/NULL
#' @param width,height inches, or functions of the plot returning inches; @param description index text
#' @return invisible TRUE if written
emit_figure <- function(ctx, name, expr, width, height, description) {
  p <- tryCatch(expr, error = function(e) { message(sprintf("skip %s: error: %s", name, conditionMessage(e))); NULL })
  if (is.null(p)) {
    ctx$figures <- dplyr::bind_rows(ctx$figures, tibble::tibble(name = name, status = "skipped", description = description, files = ""))
    return(invisible(FALSE))
  }
  w <- if (is.function(width)) width(p) else width
  h <- if (is.function(height)) height(p) else height
  ok <- tryCatch({ save_figure(p, file.path(ctx$dir, "figures"), name, w, h); TRUE },
                 error = function(e) { message(sprintf("skip %s: render error: %s", name, conditionMessage(e))); FALSE })
  ctx$figures <- dplyr::bind_rows(ctx$figures, tibble::tibble(
    name = name, status = if (ok) "written" else "failed", description = description,
    files = if (ok) sprintf("figures/%s.png, figures/%s.pdf", name, name) else ""))
  message(sprintf("figure %s: %s (%.1f x %.1f in)", name, if (ok) "written" else "failed", w, h))
  invisible(ok)
}

#' Write a table (TSV, empty strings for NA) and record it; NULL/empty tables are not written
#' @param ctx context; @param name file stem; @param df data frame; @param description index text
emit_table <- function(ctx, name, df, description) {
  if (!has_rows(df)) return(invisible(FALSE))
  readr::write_tsv(df, file.path(ctx$dir, "tables", paste0(name, ".tsv")), na = "")
  ctx$tables <- dplyr::bind_rows(ctx$tables, tibble::tibble(name = name, description = description, rows = nrow(df)))
  invisible(TRUE)
}

#' Write report_index.md listing every figure (written or skipped) and table
#' @param ctx context; @param header named character vector of run facts shown at the top
write_report_index <- function(ctx, header) {
  L <- c("# AMR genome report", "", paste0("- **", names(header), ":** ", header), "", "## Figures", "",
         "| Figure | Status | Content | Files |", "|---|---|---|---|",
         sprintf("| %s | %s | %s | %s |", ctx$figures$name, ctx$figures$status, ctx$figures$description, ctx$figures$files),
         "", "## Tables", "", "| Table | Rows | Content |", "|---|---|---|",
         sprintf("| tables/%s.tsv | %d | %s |", ctx$tables$name, ctx$tables$rows, ctx$tables$description))
  for (f in ctx$figures$name[ctx$figures$status == "written"])
    L <- c(L, "", sprintf("### %s", f), "", sprintf("![%s](figures/%s.png)", f, f))
  writeLines(L, file.path(ctx$dir, "report_index.md"))
}

#' Number of panels of a patchwork (1 for a single ggplot)
#' @param p ggplot or patchwork
n_panels <- function(p) if (inherits(p, "patchwork")) length(p$patches$plots) + 1L else 1L

#' Number of facet rows / panels of a ggplot built with facet_grid (for figure heights)
#' @param p ggplot; @param var row facet variable
n_levels <- function(p, var) length(unique(p$data[[var]]))

#' Run the whole report
#'
#' @param outdir pipeline output directory (CONTRACT layout) or a flat directory of staged tables
#' @param report_dir output directory (figures/, tables/, report_index.md)
#' @param amrplots_dir directory of this module (antibiotics.tsv, antibiotic_aliases.tsv)
#' @param opts list overriding report_defaults()
#' @return invisible context (figures and tables tibbles)
run_report <- function(outdir, report_dir, amrplots_dir, opts = list()) {
  o <- utils::modifyList(report_defaults(), opts)
  ctx <- new_report(report_dir)
  d <- load_outdir(outdir, fix_us_georgia = o$fix_us_georgia)
  found <- names(Filter(function(x) !is.na(x), d$paths))
  message("tables found: ", paste(found, collapse = ", "))
  species <- o$species %||% (if (has_rows(d$qc)) names(sort(table(d$qc$species), decreasing = TRUE))[1] else NULL)
  ab <- read_antibiotics(file.path(amrplots_dir, "antibiotics.tsv"))
  aliases <- read_aliases(file.path(amrplots_dir, "antibiotic_aliases.tsv"))
  tools <- intersect(TOOLS, names(d$hits))
  analysed <- unique(unlist(lapply(tools, function(t) tool_universe(d, t))))
  meta <- if (has_rows(d$metadata)) dplyr::filter(d$metadata, sample %in% analysed | !length(analysed)) else NULL

  # ---- QC ------------------------------------------------------------------------------------
  emit_figure(ctx, "qc_overview", plot_qc_overview(d$candidates, d$qc, o), 7.2, 5.2,
              "Candidate assemblies per source and quality tier; QC fail reasons; CheckM completeness vs contamination with thresholds; genome length and GC.")
  if (has_rows(d$qc)) emit_table(ctx, "qc_status_counts", dplyr::count(d$qc, species, tier, qc_status), "Genomes per species x tier x QC status.")

  # ---- AMR prevalence ------------------------------------------------------------------------
  cprev <- class_prevalence(d$class_presence)
  mdd <- multidrug_distribution(d$class_presence)
  emit_figure(ctx, "amr_classes", combine_panels(list(plot_class_prevalence(cprev), plot_multidrug(mdd)), ncol = 2, widths = c(1.2, 1)),
              7.2, function(p) 1.4 + 0.16 * dplyr::n_distinct(cprev$drug_class),
              "Drug-class prevalence per tool (Wilson 95% intervals); genomes by number of resistance classes (subclasses merged, MLS counted once).")
  gprev <- gene_prevalence(d$presence, o$top_genes)
  emit_figure(ctx, "amr_genes", plot_gene_prevalence(gprev), 7.2,
              function(p) 0.8 + 0.12 * max(table(gprev$tool)),
              sprintf("Prevalence of the %d most common genes / point mutations per tool (Wilson 95%% intervals).", o$top_genes))
  emit_table(ctx, "class_prevalence", cprev, "Genomes with each drug class per tool, Wilson 95% interval.")
  emit_table(ctx, "gene_prevalence", matrix_prevalence(d$presence, "gene"), "Genomes with each gene per tool, Wilson 95% interval.")
  emit_table(ctx, "multidrug_distribution", mdd, "Genomes by number of resistance classes per tool.")

  # ---- RGI vs AMRFinderPlus ------------------------------------------------------------------
  cc <- d$class_conc %||% class_concordance_from_presence(d$class_presence)
  both <- if (length(tools) == 2) intersect(tool_universe(d, "RGI"), tool_universe(d, "AMRFinderPlus")) else character()
  gc <- d$gene_conc %||% (if (length(both)) gene_concordance_from_hits(d$hits, both) else NULL)
  emit_figure(ctx, "concordance", plot_concordance(cc, gc, o$top_discordant), 7.2,
              function(p) 2.2 + 0.11 * (if (has_rows(cc)) nrow(cc) else 0) + 0.11 * o$top_discordant,
              "RGI vs AMRFinderPlus: share of genomes with a class called by both or one tool; Cohen's kappa per class (dashed line 0.6); genes with the most discordant calls.")
  emit_table(ctx, "class_concordance", cc, if (is.null(d$class_conc)) "Class concordance computed from the class presence matrices." else "Copy of compare/class_concordance.tsv.")
  emit_table(ctx, "gene_concordance", gc, if (is.null(d$gene_conc)) "Gene concordance computed from the hit tables (gene_key)." else "Copy of compare/gene_concordance.tsv.")

  # ---- mobile elements -----------------------------------------------------------------------
  emit_figure(ctx, "mge_overview", plot_mge_overview(d$elements, d$genomad_summary, d$locations), 7.2, 5,
              "geNomad elements per genome by class; plasmid length distribution; AMRFinderPlus genes by drug class and location.")
  trk <- if (has_rows(d$elements)) complete_genomes(d$elements, d$metadata, d$qc, o$max_track_genomes, d$locations) else character()
  emit_figure(ctx, "mge_replicons", plot_replicon_tracks(d$elements, d$locations, d$qc, d$metadata, o$max_track_genomes), 7.2,
              function(p) 1.6 + 1.0 * length(trk) + 0.3 * sum(d$elements$element_class != "provirus" & d$elements$sample %in% trk),
              sprintf("Up to %d single-chromosome assemblies (complete, or one non-MGE contig), those with AMR genes on MGEs first: chromosome with proviruses and AMR genes; plasmid and virus contigs with AMR genes. Every genome is summarised in mge_genomes.", o$max_track_genomes))
  flags <- if (has_rows(d$elements) || has_rows(d$genomad_summary)) mge_genome_flags(d$elements, d$genomad_summary, d$locations) else NULL
  n_gl <- if (has_rows(d$locations) && has_rows(flags)) min(25, dplyr::n_distinct(d$locations$gene[d$locations$sample %in% flags$sample])) else 0
  n_ll <- if (has_rows(d$lineages) && has_rows(flags)) min(15, dplyr::n_distinct(d$lineages$lineage[d$lineages$sample %in% flags$sample & !is.na(d$lineages$lineage)])) else 0
  emit_figure(ctx, "mge_genomes", plot_mge_genomes(d$elements, d$genomad_summary, d$locations, d$lineages), 7.2,
              function(p) max(2.4, (if (n_ll) max(1.8, 0.6 + 0.2 * n_ll) else 1.8) + (if (n_gl) 0.9 + 0.15 * n_gl else 0)),
              "All genomes analysed by geNomad: % carrying >= 1 plasmid, provirus or virus and % with an AMR gene on an MGE (Wilson 95%); the same by PopPUNK lineage (with lineages); share of each common AMR gene's copies by location (gene (genomes carrying it); AMRFinderPlus when present).")
  emit_table(ctx, "mge_genome_flags", flags, "Per genome: >= 1 plasmid / provirus / virus, AMR genes on MGEs vs chromosome (location tool).")
  emit_table(ctx, "amr_gene_locations", if (has_rows(flags)) amr_gene_locations(d$locations, flags$sample, Inf) else NULL, "Per AMR gene: copies by location and genomes carrying it, over all genomes analysed by geNomad.")
  if (has_rows(d$locations)) emit_table(ctx, "amr_location_counts", dplyr::count(d$locations, tool, location, drug_class), "AMR hits per tool x location x drug class.")

  # ---- MGE clusters (vclust PTUs / vOTUs) and length bins -----------------------------------------
  emit_figure(ctx, "mge_length_bins", plot_mge_length_bins(d$mge_length_bins, d$mge_clusters), 7.2, 5.2,
              "geNomad elements by length bin (mge_length_bins): length distribution per class with the bin edges; % of elements carrying an AMRFinderPlus gene per bin and class (Wilson 95%; label = elements); plasmid PTUs and virus/provirus vOTUs per bin, shared vs singleton.")
  n_top <- if (has_rows(d$mge_cluster_summary)) min(o$top_mge_clusters, sum(d$mge_cluster_summary$n_genomes >= 2, na.rm = TRUE)) else 0
  emit_figure(ctx, "mge_clusters", plot_mge_clusters(d$mge_cluster_summary, d$mge_clusters, d$lineages, d$genomad_summary, o$top_mge_clusters), 7.2,
              function(p) 1.2 + 0.16 * max(1, n_top),
              sprintf("Up to %d MGE clusters shared by >= 2 genomes, by genome prevalence (vclust: plasmid PTUs, IMG/PR settings; virus/provirus vOTUs, MIUViG 95%% ANI / 85%% coverage); label = representative length and most frequent AMRFinderPlus genes; with PopPUNK lineages, %% of each large lineage's genomes carrying each cluster.", o$top_mge_clusters))
  emit_table(ctx, "mge_length_bins", d$mge_length_bins, "Copy of mge_clusters/mge_length_bins.tsv.")

  # ---- maps ----------------------------------------------------------------------------------
  geo <- NULL
  if (has_rows(meta) && any(!is.na(meta$iso3))) {
    geo <- world_geometry()
    pref <- intersect(c("AMRFinderPlus", "RGI"), names(d$class_presence))[1]
    mdr <- if (!is.na(pref)) count_classes(d$class_presence[[pref]]) %>% dplyr::select(sample, multidrug) else NULL
    cs <- country_summary(meta, mdr, o$min_genomes_map)
    emit_figure(ctx, "map_overview", plot_map_overview(cs, geo, o$min_genomes_map), 7.2, function(p) 2.4 * ceiling(n_panels(p) / 2) + 0.2,
                sprintf("Genomes per country, median collection year, %s%% invasive isolates; grey = fewer than %d genomes.", if (is.na(pref)) "" else sprintf("%% multidrug genotype (%s, >=3 classes), ", pref), o$min_genomes_map))
    emit_table(ctx, "country_summary", cs, "Per-country genomes, median year, % invasive, % multidrug.")
    for (t in names(d$class_presence))
      emit_figure(ctx, paste0("map_classes_", t), plot_map_classes(d$class_presence[[t]], meta, geo, o$min_genomes_map, o$map_classes, t), 7.2, 6.2,
                  sprintf("%s: %% of genomes with each of the %d most prevalent drug classes per country.", t, o$map_classes))
  } else {
    emit_figure(ctx, "map_overview", skip_figure("map_overview", "no metadata with countries"), 1, 1, "Country choropleths.")
  }

  # ---- genotype vs laboratory phenotype -------------------------------------------------------
  pbp_drugs <- if (has_rows(d$spn_pbp_calls)) unique(d$spn_pbp_calls$antibiotic) else character()
  drugs <- choose_drugs(d$phenotypes, ab, d$card_drugs, aliases, pbp_drugs, o$min_res)
  states <- if (length(drugs) && (length(tools) || length(pbp_drugs))) genotype_states(d, drugs, ab, aliases, o$top_k_states) else NULL
  if (has_rows(states)) {
    emit_table(ctx, "genotype_states", states, "Genotype state per source x genome x antibiotic, with its basis (AMRrules rule / AMRFinderPlus core without rule / CARD drug annotation / CDC PBP predictor); docs/MARKERS.md.")
    dm <- attr(states, "drug_map")
    if (has_rows(dm)) emit_table(ctx, "antibiotic_card_map", dm, "Laboratory antibiotic -> CARD drug used to match markers (how: name, synonym or alias; NA = not matched, no genotype state).")
  }
  if (has_rows(d$amrrules_coverage)) emit_table(ctx, "amrrules_coverage", d$amrrules_coverage, "AMRrules ruleset applied per species (none = drug mapping only, every call 'no rule').")
  if (has_rows(d$amrrules_genome_summary)) emit_table(ctx, "amrrules_genome_summary", d$amrrules_genome_summary, "Copy of amrrules/amrrules_genome_summary.tsv: the AMRrules engine's own per genome x CARD drug/class clinical category (S/I/R), phenotype, evidence grade and the markers behind it. Species without a ruleset get drug mapping only, so every call is listed as 'no rule' and no category is predicted (amrrules_coverage).")
  summ <- resistant_marker_summary(states, d$phenotypes)
  emit_table(ctx, "resistant_marker_summary", summ, "Lab-resistant isolates carrying a marker, per antibiotic and source (Wilson 95%).")
  perf <- genotype_lab_performance(states, d$phenotypes)
  emit_table(ctx, "genotype_lab_performance", perf, "Per source x antibiotic: TP/FN/FP/TN against laboratory Resistant/Susceptible (I/NS counted, not reclassified); sensitivity, specificity, PPV, NPV with Wilson 95% intervals.")
  emit_figure(ctx, "genotype_performance", genotype_performance_plot(perf, ab, o$min_n), 7.2,
              function(p) 1.2 + 0.32 * dplyr::n_distinct(p$data$drug),
              sprintf("Sensitivity and specificity of each genotype source against laboratory R/S per antibiotic (Wilson 95%%); antibiotics with >= %d lab R (or S) genomes.", o$min_n))
  pc <- genotype_performance_by_country(states, d$phenotypes, meta, o$min_n, o$max_countries)
  het <- country_heterogeneity(pc)
  emit_table(ctx, "genotype_performance_by_country", pc, sprintf("Per source x antibiotic x isolate country (the %d countries with most lab R/S isolates; >= %d lab R + S isolates) and 'All countries': TP/FN/FP/TN against laboratory Resistant/Susceptible; sensitivity, specificity, categorical agreement (Wilson 95%%); very major error rate = 100 - sensitivity, major error rate = 100 - specificity.", o$max_countries, o$min_n))
  emit_table(ctx, "genotype_performance_country_heterogeneity", het, "Per source x antibiotic: range of sensitivity and specificity across countries and chi-squared test (Monte-Carlo p, 2000 replicates) that marker carriage among lab-R (sensitivity) or lab-S (specificity) isolates does not differ by country.")
  emit_figure(ctx, "genotype_performance_country", genotype_performance_country_plot(pc, het, ab), 7.2,
              function(p) 1.3 + 0.17 * dplyr::n_distinct(p$data$key) + 0.25 * dplyr::n_distinct(p$data$drug),
              sprintf("Genotype prediction vs laboratory R/S by isolate country: sensitivity, specificity and categorical agreement per antibiotic and genotype source (Wilson 95%%; diamond = all countries). Up to 6 antibiotics (most lab-tested) and, per antibiotic, the 8 countries with most lab R/S isolates (>= %d); label = lab R / lab S isolates; strip p = smallest chi-squared p for differences between countries. All %d countries are in the table.", o$min_n, o$max_countries))
  pairs <- pbp_mic_pairs(d$spn_pbp_calls, d$bvbrc_amr)
  emit_table(ctx, "pbp_mic_agreement", pbp_mic_agreement(pairs), "CDC PBP predicted vs laboratory MIC: essential agreement (within one doubling dilution) per antibiotic, Wilson 95%.")
  emit_table(ctx, "pbp_mic_pairs", pairs, "Every genome x antibiotic with a CDC PBP predicted MIC and one laboratory MIC.")
  if (has_rows(pairs))
    emit_figure(ctx, "pbp_mic_agreement", pbp_mic_plot(pairs, ab), 7.2, function(p) 1.0 + 2.2 * ceiling(dplyr::n_distinct(p$data$drug) / 3),
                "CDC PBP predicted vs laboratory MIC (counts); blue = within one doubling dilution.")
  # ---- isolates processed and S/R calls (lab where known, else genotype prediction) ----------------
  cdrugs <- call_drugs(d, ab, drugs, pbp_drugs, o$min_n, o$max_call_drugs)
  cstates <- if (length(cdrugs) && (length(tools) || length(pbp_drugs))) {
    if (setequal(cdrugs, drugs) && has_rows(states)) states else genotype_states(d, cdrugs, ab, aliases, o$top_k_states)
  } else NULL
  calls <- resistance_calls(cstates, d$phenotypes)
  cnt <- call_counts(calls)
  lp <- lab_predicted_counts(calls)
  n_bars <- if (has_rows(lp)) nrow(dplyr::distinct(lp, drug, bar)) else 0
  emit_figure(ctx, "isolates_resistance", plot_isolates_resistance(d, lp, ab), 7.2,
              function(p) 2.2 + 0.13 * n_bars + 0.06 * (if (has_rows(lp)) dplyr::n_distinct(lp$drug) else 0),
              "A isolates reaching each pipeline stage (discovered = one per BioSample). B per antibiotic, over the same isolates: laboratory call (R / I-NS / S / not reported) directly above the in silico prediction of each genotype source (marker present = R; docs/MARKERS.md); inside = % R, right = isolates. Antibiotics ordered by % lab R.")
  emit_table(ctx, "lab_vs_predicted_counts", lp, "Per antibiotic: isolates by laboratory call (incl. not reported) and by each source's prediction, over the isolates with a genotype state.")
  emit_table(ctx, "isolate_stages", isolate_funnel(d), "Isolates per pipeline stage.")
  emit_table(ctx, "resistance_calls", calls, "Per source x isolate x antibiotic: lab call, genotype prediction, call used (lab if known) and its basis.")
  emit_table(ctx, "resistance_call_counts", cnt, "Isolates per source x antibiotic x call (lab or predicted).")

  # ---- population structure: PopPUNK lineages and Gubbins recombination -----------------------------
  lin_cp <- d$class_presence[[intersect(c("AMRFinderPlus", "RGI"), names(d$class_presence))[1] %||% ""]]
  n_lin <- if (has_rows(d$lineages)) min(o$top_lineages, dplyr::n_distinct(stats::na.omit(d$lineages$lineage))) else 0
  emit_figure(ctx, "lineages", plot_lineages(d$lineages, calls, lin_cp, ab, o$top_lineages), 7.2,
              function(p) 1.6 + 0.17 * n_lin,
              sprintf("PopPUNK lineages (external designation, else PP<cluster>), %d largest: genomes; %% isolates R or I per antibiotic (lab call where known, else %s prediction); %% genomes with each drug class.",
                      o$top_lineages, intersect(c("AMRFinderPlus", "RGI"), unique(calls$source))[1] %||% "genotype"))
  emit_table(ctx, "lineage_summary", lineage_summary(d$lineages, calls, lin_cp), "Per lineage: genomes, % R or I per antibiotic, % with each drug class.")
  # Putative origins: the type of genetic change behind each determinant (origins.R). `mechanism` separates a
  # point mutation from an acquired gene; mge_amr/amr_locations.tsv says whether a mobile element carries it.
  otool <- intersect(c("AMRFinderPlus", "RGI"), names(d$hits))[1]
  ho <- if (is.na(otool)) NULL else hit_origins(d$hits[[otool]], d$locations)
  oc <- origin_by_class(ho)
  n_ocls <- if (has_rows(oc)) dplyr::n_distinct(oc$drug_class) else 1
  emit_figure(ctx, "resistance_origins", plot_resistance_origins(oc, o$origin_top_classes), 7.2,
              1.1 + 0.24 * min(n_ocls, o$origin_top_classes),
              sprintf("Putative origin of the resistance to each drug class (%s hits that pass the filters, the %d classes in most genomes; genomes carrying the class in brackets): %% of determinants that are point mutations and %% that are acquired genes, split by whether geNomad placed the gene on a plasmid or a prophage. \"No MGE\" means geNomad called no element on that contig, not that the gene is native; \"location unknown\" means geNomad was not run. Intrinsic hits are excluded, as everywhere in the report.",
                      otool %||% "annotation", o$origin_top_classes))
  emit_table(ctx, "resistance_origins", oc, "Per drug class x origin: determinants, genomes and % of determinants.")
  emit_table(ctx, "amr_hit_origins", if (has_rows(ho))
    dplyr::select(ho, dplyr::any_of(c("sample", "tool", "gene", "gene_key", "drug_class", "mechanism",
                                      "scope", "contig", "start", "end", "location", "origin"))) else NULL,
    "One row per passing AMR hit: its mechanism, its geNomad location and the origin class derived from them.")
  # bounded to the antibiotics the report already works with: the full table would be every genome x every
  # antibiotic in the reference list, almost all of it "No determinant"
  odrugs <- unique(c(if (has_rows(d$phyloamr_traits)) as.character(d$phyloamr_traits$drug) else character(),
                     if (has_rows(calls)) as.character(calls$drug) else character()))
  om <- drug_origin_mix(ho, ab, drugs = if (length(odrugs)) odrugs else NULL,
                        samples = if (has_rows(d$qc)) unique(d$qc$sample) else NULL)
  emit_table(ctx, "drug_origin_mix", om,
             "Per genome x antibiotic: whether its resistance comes from a mutation, an acquired gene, a mobile element, or both kinds.")
  cc <- if (isTRUE(o$tree_classes) && !is.na(otool)) class_counts(d$class_presence[[otool]]) else NULL
  ci <- composition_input(d$lineages, meta, o$area_group)
  comp <- composition_over_time(ci, o$area_location, o$bin_years, o$min_year, o$min_n, o$area_top)
  emit_figure(ctx, "composition_area", plot_composition_area(comp, o$area_group, o$area_palette), 7.2, 2.8,
              sprintf("Composition of %s through time: %% of isolates per %s and collection-year bin (bins with >= %d isolates; the %d largest groups, the rest as Other).",
                      if (has_rows(comp)) comp$location[1] else "the busiest location",
                      tolower(unname(COMPOSITION_GROUPS[o$area_group])), o$min_n, o$area_top))
  emit_table(ctx, "composition_over_time", comp, "Per location x year bin x group: isolates, bin total and fraction (composition_area).")
  rot <- resistance_over_time(ci, calls, o$time_drugs, o$area_location, o$bin_years, o$min_year, o$min_n,
                              o$area_top, o$time_min_n, o$time_max_drugs)
  # only the phylo subsample is on the trees, so the Muller panel bins at least 5 years unless told otherwise
  mb <- if (!is.null(o$muller_bin_years) && o$muller_bin_years > 0) o$muller_bin_years else max(o$bin_years, 5)
  mt <- muller_tables(d$phyloamr_clusters, d$lineages, meta, o$muller_drug, mb, o$min_year,
                      o$muller_location, o$area_top)
  tc <- dynamics_tree_cluster(mt, d$trees, o$tree_cluster)
  tt <- dynamics_tree(d$trees, tc)
  # the columns beside every tree: S/R per antibiotic, the origin of the focal drug, the class burden
  annot <- tree_annotation(d$phyloamr_traits, o$tree_drugs, o$tree_max_drugs, cc,
                           if (isTRUE(o$tree_origin)) om else NULL,
                           origin_drug = if (nzchar(o$tree_origin_drug %||% "")) o$tree_origin_drug else
                             if (is.null(mt)) NULL else mt$drug, ab = ab)
  emit_table(ctx, "gain_event_origins", gain_event_origins(d$phyloamr_clusters, om),
             "Per phyloAMR gain event: its tips, and whether the resistance there is a mutation, an acquisition, or mixed.")
  emit_figure(ctx, "lineage_dynamics",
              plot_lineage_dynamics(comp, rot, mt, o$area_group, o$area_palette, ab,
                                    tt$tree, d$phyloamr_traits, tc, tt$dates, annot),
              7.2, function(p) 2.7 * n_panels(p) + 0.035 * max(0, (if (is.null(tt$tree)) 0 else length(tt$tree$tip.label)) - 25),
              sprintf("Dynamics of %s: %% of isolates per %s and collection-year bin; %% R or I through time per group (cells with >= %d isolates, groups present in >= 2 bins) and over all isolates; with --run_phylo, a Muller plot of the %s clades phyloAMR reconstructed inside each lineage (phylogenetic clusters numbered per lineage, singletons pooled as emergences; %d-year bins over the phylo-subsampled genomes of %s), and %s's clonal genealogy (%s) with each tip's state (lab phenotype where known, else predicted) and its gain event, ladderized, with the ClonalFrame2 clade posterior support (%%) printed at each node, and beside the tips a susceptible/resistant square per antibiotic, the putative origin of that resistance (point mutation, acquired gene, mobile element, or both kinds) and a bar for the number of drug classes the genome carries a determinant for.",
                      if (has_rows(comp)) comp$location[1] else "the busiest location",
                      tolower(unname(COMPOSITION_GROUPS[o$area_group])), o$time_min_n,
                      if (!is.null(mt)) mt$drug else "resistance", mb,
                      if (nzchar(o$muller_location %||% "")) o$muller_location else "every location",
                      if (is.na(tc)) "no lineage" else cluster_label(tc),
                      if (has_rows(tt$dates)) "BactDating calendar axis, 95% credible interval per node" else
                        "ClonalFrame2, substitutions per site"))
  emit_table(ctx, "resistance_over_time", rot, "Per location x antibiotic x group x year bin: isolates, isolates R or I and %.")
  emit_figure(ctx, "lineage_trees",
              plot_lineage_trees(d$trees, d$phyloamr_traits, mt$ids, mt$drug,
                                 if (is.null(mt)) NULL else muller_colours(mt, o$area_palette), o$tree_top,
                                 o$tree_min_tips, annot = annot),
              7.2, function(p) 0.9 * n_panels(p) + 0.045 * sum(vapply(tree_clusters(d$trees, o$tree_top, o$tree_min_tips),
                    function(c) length((d$trees$dated[[c]] %||% d$trees$medoid[[c]])$tip.label), 0L)),
              sprintf("Clonal genealogy of the %d largest lineages with a tree (>= %d genomes): %s, tips coloured by the state phyloAMR analysed and marked with their gain event, the ClonalFrame2 clade posterior support (%%) printed at each node. Right of the tips: one susceptible/resistant square per antibiotic (%s; lab phenotype where known, else predicted), the putative origin of %s resistance (point mutation, acquired gene, mobile element, or both kinds), and a bar for the number of drug classes the genome has a determinant for.",
                      length(tree_clusters(d$trees, o$tree_top, o$tree_min_tips)), o$tree_min_tips,
                      if (length(d$trees$dated)) "BactDating calendar axis with 95% credible intervals" else
                        "ClonalFrame2, substitutions per site",
                      if (is.null(annot) || !length(annot$drugs)) "none available" else
                        paste(annot$labels, collapse = ", "),
                      if (is.null(annot) || !has_rows(annot$origins)) "that" else
                        (annot$origins$drug[1] %||% "that")))
  emit_figure(ctx, "ne_history",
              plot_ne_history(d$ne, if (is.null(mt)) NULL else muller_colours(mt, o$area_palette),
                              palette = o$area_palette),
              7.2, 2.8,
              "Effective population size of each lineage through time (mlesky skygrid on the BactDating tree; log axis, band = parametric bootstrap 95% interval).")
  emit_table(ctx, "ne", d$ne, "Per lineage x skygrid point: effective population size with its bootstrap interval.")
  emit_table(ctx, "node_support", d$node_support,
             "Per lineage x tree node: clade posterior support (proportion of post-burn-in ClonalFrame2 trees holding the clade).")
  emit_table(ctx, "muller_populations", if (!is.null(mt)) dplyr::mutate(mt$pop, drug = mt$drug) else NULL,
             "Per year bin x Muller identity (lineage background, spread clade or pooled emergences): isolates on the phyloAMR trees.")
  rs <- recombination_summary(d$gubbins, d$cluster_summary)
  emit_figure(ctx, "recombination", plot_recombination(d$gubbins, d$cluster_summary), 7.2,
              function(p) 0.9 + 0.22 * min(25, if (has_rows(rs)) nrow(rs) else 1),
              "Gubbins per lineage cluster (genomes in brackets): r/m = SNPs inside / outside recombination over all branches; recombination blocks overlapping each position of the cluster's reference-mapped alignment.")
  emit_table(ctx, "recombination_summary", rs, "Per Gubbins cluster: genomes, branches, SNPs inside/outside recombination, r/m, blocks, bases in recombination.")

  if (has_rows(d$phenotypes) && has_rows(meta) && length(drugs)) {
    if (!is.null(geo)) {
      ns <- country_nonsusceptible(d$phenotypes, meta, drugs, o$min_tested_map)
      emit_figure(ctx, "map_phenotype", plot_map_phenotype(ns, geo, ab, drugs, o$min_tested_map), 7.2,
                  function(p) 1.85 * ceiling(n_panels(p) / 2) + 0.7,
                  sprintf("Laboratory non-susceptible (R, I or NS) per antibiotic and country; grey = fewer than %d tested.", o$min_tested_map))
      emit_table(ctx, "country_nonsusceptible", ns, "Per-country laboratory non-susceptibility per antibiotic.")
    }
    mb <- add_year_bins(meta, o$bin_years, o$min_year)
    freq <- if (has_rows(states)) frequency_by_country_time(states, mb, d$phenotypes, o$min_n) else NULL
    emit_figure(ctx, "trend_by_country", plot_frequency_by_country(freq, ab, max_countries = o$max_countries, drugs = drugs), 7.2,
                function(p) 1.0 + 0.85 * n_levels(p, "country"),
                sprintf("Genomes with a marker (per tool) and lab-resistant isolates per %d-year bin and country, Wilson 95%% ribbons; cells with >= %d genomes or tested isolates.", o$bin_years, o$min_n))
    emit_table(ctx, "frequency_by_country_bin", freq, "Marker and lab-resistance frequency per source x antibiotic x country x year bin.")
    shares <- if (has_rows(states)) resistant_state_shares(states, mb, d$phenotypes, o$min_res) else NULL
    emit_figure(ctx, "resistant_states", plot_resistant_states(shares, state_colours(states), ab, o$bin_years, o$max_countries, drugs = drugs),
                function(p) max(7.2, 1.4 + 0.85 * dplyr::n_distinct(paste(p$data$drug, p$data$tool))),
                function(p) 1.8 + 0.9 * n_levels(p, "country"),
                sprintf("Genotype states among lab-resistant isolates per %d-year bin (shares sum to 1; numbers = resistant isolates), by country, antibiotic and tool.", o$bin_years))
    emit_table(ctx, "resistant_state_shares", shares, "Share of genotype states among lab-resistant isolates per cell.")
  } else {
    for (f in c("map_phenotype", "trend_by_country", "resistant_states"))
      emit_figure(ctx, f, skip_figure(f, "no laboratory phenotypes, metadata or antibiotics with enough resistant isolates"), 1, 1, "Genotype vs laboratory phenotype.")
  }

  write_report_index(ctx, c(
    `Input` = normalizePath(outdir), `Species` = species %||% "not given",
    `Genotype states` = if (has_rows(d$amrrules_markers)) {
      cov <- d$amrrules_coverage
      paste0("AMRrules (", if (has_rows(cov)) paste(sprintf("%s: %s", cov$species, cov$ruleset), collapse = "; ") else "coverage unknown",
             "); RGI: CARD drug annotation", if (length(pbp_drugs)) "; S. pneumoniae beta-lactams: CDC PBP predictor" else "")
    } else "harmonised drug_class (AMRrules not run)",
    `Tools` = if (length(tools)) paste(tools, collapse = ", ") else "none",
    `Genomes analysed` = format(length(analysed), big.mark = ","),
    `Lineages` = if (has_rows(d$lineages)) sprintf("%d PopPUNK lineages", dplyr::n_distinct(stats::na.omit(d$lineages$lineage))) else "not run",
    `Gubbins clusters` = if (has_rows(rs)) as.character(nrow(rs)) else "not run",
    `Thresholds` = sprintf("min_n %d, min_res %d, bin_years %d, map min genomes %d, map min tested %d",
                           o$min_n, o$min_res, o$bin_years, o$min_genomes_map, o$min_tested_map),
    `Tables found` = paste(found, collapse = ", ")))
  invisible(ctx)
}
