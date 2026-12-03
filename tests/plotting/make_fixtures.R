#!/usr/bin/env Rscript
# make_fixtures.R - convert existing real analysis outputs into CONTRACT-format pipeline output directories
# (docs/CONTRACT.md) for testing the plotting track.
#
# Inputs
#   --card-dir   CARD project: analysis_amrfinder/hits_filtered.tsv (AMRFinderPlus, 8,355 S. pneumoniae genomes),
#                results/<sample>.rgi.txt (raw RGI per genome), metadata/metadata.tsv,
#                metadata/bvbrc_amr_phenotypes.tsv, genotype_phenotype/phenotypes_collapsed.tsv
#   --mobile-dir Klebsiella project: genomead_output/<prefix>_summary/ (geNomad), <prefix>.fna (assembly),
#                analysis/<sample>.amrfinder.tsv, analysis/metadata/{metadata,bvbrc_amr_phenotypes}.tsv
#   drug_class_map_fixture.tsv and gene_aliases_fixture.tsv (next to this script): test-only stand-ins for the
#   Annotation track's assets/drug_class_map.tsv and assets/gene_aliases.tsv
# Outputs (--out, default <script dir>/fixtures)
#   spn/  discover/candidates.tsv  metadata/{metadata,phenotypes_collapsed}.tsv  qc/{qc_summary,qc_pass}.tsv
#         amrfinder/ and rgi/ {*_hits, *_presence, *_class_presence, *_genome_summary}.tsv
#   kpn/  the same for AMRFinderPlus only, plus genomad/{genomad_elements,genomad_genome_summary}.tsv and
#         mge_amr/amr_locations.tsv
# Filters reproduce the verified analyses: AMRFinderPlus passes = Type AMR and Scope core (incl. POINT);
# RGI passes = Perfect/Strict, identity >= 90, reference length >= 80 %, variant models only for --variant-genus.
# Tiers, qc_status and fail_reasons are recomputed here from reported metadata with the CONTRACT thresholds;
# they stand in for the Retrieval QC track's output and are not its result.
# Usage: Rscript tests/plotting/make_fixtures.R --card-dir CARD --mobile-dir mobile [--out DIR] [--max-genomes 0]
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(stringr); library(purrr) })

# ------------------------------------------------------------------ CLI
#' Parse --key value arguments; print help on --help
parse_cli <- function(args) {
  def <- list(`card-dir` = NULL, `mobile-dir` = NULL, out = NULL, `max-genomes` = "0", seed = "42",
              `variant-genus` = "Streptococcus", `min-identity` = "90", `min-coverage` = "80")
  if (any(args %in% c("-h", "--help")) || !length(args)) {
    cat("Usage: make_fixtures.R --card-dir DIR --mobile-dir DIR [--out DIR] [--max-genomes N (0 = all)]\n",
        "       [--seed 42] [--variant-genus Streptococcus] [--min-identity 90] [--min-coverage 80]\n", sep = "")
    quit(status = 0, save = "no")
  }
  for (i in seq(1, length(args), 2)) {
    k <- sub("^--", "", args[i]); if (!k %in% names(def)) stop("unknown option ", args[i]); def[[k]] <- args[i + 1]
  }
  def
}

script_dir <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
}

# ------------------------------------------------------------------ helpers
#' Read a TSV as character (CRLF-safe), "" and NA -> NA
rd <- function(f) read_tsv(f, col_types = cols(.default = "c"), na = c("", "NA"), progress = FALSE, show_col_types = FALSE)

#' Write a CONTRACT table: logical -> true/false, NA -> ""
write_contract <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  df <- mutate(df, across(where(is.logical), ~ ifelse(is.na(.x), "", ifelse(.x, "true", "false"))))
  write_tsv(df, path, na = "")
  message(sprintf("wrote %s (%d rows)", path, nrow(df)))
}

HIT_COLS <- c("sample", "tool", "gene", "gene_key", "drug_class", "tool_class", "mechanism", "scope", "contig", "start",
              "end", "strand", "identity", "coverage", "evidence", "passes_filter", "filter_reason")

#' Harmonise raw class strings: tokens mapped via the class map; unmapped mandatory tokens -> "other"
#' @param tool tool name; @param raw raw class strings; @param split token separator regex
#' @param extra optional second strings whose tokens are added only when they map (AMRFinderPlus Subclass)
harmonise <- function(tool, raw, split, cmap, extra = NULL) {
  m <- cmap[cmap$tool == tool, ]
  map1 <- function(x, strict) {
    if (is.na(x) || !nzchar(x)) return(character())
    t <- tolower(trimws(str_split(x, split)[[1]]))
    hit <- m$drug_class[match(t, m$tool_class)]
    out <- unlist(str_split(na.omit(hit), ";"))
    if (strict && any(is.na(hit))) out <- c(out, "other")
    out
  }
  key <- paste(raw, extra %||% "", sep = "\r")
  u <- unique(key)
  val <- vapply(u, function(k) {
    p <- str_split(k, "\r")[[1]]
    cl <- unique(c(map1(p[1], TRUE), if (!is.null(extra)) map1(p[2], FALSE)))
    paste(sort(cl), collapse = ";")
  }, "")
  unname(val[match(key, u)])
}
`%||%` <- function(a, b) if (is.null(a)) b else a

#' CONTRACT gene_key: lower case alphanumerics, point-mutation suffix removed, aliases applied
gene_key_of <- function(gene, mechanism, aliases) {
  base <- ifelse(mechanism == "point" & str_detect(gene, "_[A-Za-z*]+[0-9]+"), sub("_.*$", "", gene), gene)
  k <- gsub("[^a-z0-9]", "", tolower(base))
  i <- match(k, aliases$from_key)
  ifelse(is.na(i), k, aliases$to_key[i])
}

#' AMRFinderPlus raw table (Name, Element symbol, ...) -> CONTRACT hits
amrfinder_to_hits <- function(raw, cmap, aliases) {
  raw %>% transmute(
    sample = Name, tool = "AMRFinderPlus", gene = `Element symbol`,
    mechanism = ifelse(str_detect(coalesce(Subtype, ""), "^POINT"), "point", "gene"),
    drug_class = harmonise("AMRFinderPlus", Class, "/", cmap, extra = Subclass), tool_class = Class,
    scope = Scope, contig = `Contig id`, start = Start, end = Stop, strand = Strand,
    identity = `% Identity to reference`, coverage = `% Coverage of reference`, evidence = Method, type = Type) %>%
    mutate(gene_key = gene_key_of(gene, mechanism, aliases),
           filter_reason = case_when(type != "AMR" ~ "not_amr_type", scope == "plus" ~ "plus_scope", TRUE ~ NA_character_),
           passes_filter = is.na(filter_reason)) %>%
    select(all_of(HIT_COLS))
}

#' Raw RGI .txt files -> CONTRACT hits
rgi_to_hits <- function(files, cmap, aliases, genus, min_id, min_cov) {
  cols <- c("Contig", "Start", "Stop", "Orientation", "Cut_Off", "Best_Hit_ARO", "Best_Identities", "Model_type",
            "Drug Class", "Percentage Length of Reference Sequence")
  raw <- map_dfr(split(files, ceiling(seq_along(files) / 400)), function(ff)
    read_tsv(ff, col_select = all_of(cols), id = "file", col_types = cols(.default = "c"), progress = FALSE, na = c("", "NA", "n/a")))
  raw %>% transmute(
    sample = sub("\\.rgi\\.txt$", "", basename(file)), tool = "RGI", gene = Best_Hit_ARO,
    mechanism = case_when(str_detect(Model_type, "rRNA") ~ "rrna", str_detect(Model_type, "variant") ~ "point", TRUE ~ "gene"),
    drug_class = harmonise("RGI", `Drug Class`, ";", cmap), tool_class = `Drug Class`, scope = "core",
    contig = Contig, start = Start, end = Stop, strand = Orientation,
    identity = as.numeric(Best_Identities), coverage = as.numeric(`Percentage Length of Reference Sequence`), evidence = Cut_Off) %>%
    mutate(gene_key = gene_key_of(gene, mechanism, aliases),
           filter_reason = case_when(evidence == "Loose" ~ "loose", identity < min_id ~ "identity",
                                     coalesce(coverage, 100) < min_cov ~ "coverage",
                                     mechanism != "gene" & !str_detect(gene, regex(genus, ignore_case = TRUE)) ~ "variant_other_genus",
                                     TRUE ~ NA_character_),
           passes_filter = is.na(filter_reason)) %>%
    select(all_of(HIT_COLS))
}

#' 0/1 presence matrix over `universe` from long (sample, feature) pairs
presence_matrix <- function(pairs, universe) {
  pairs <- distinct(pairs) %>% filter(sample %in% universe, !is.na(feature), feature != "")
  ord <- count(pairs, feature, sort = TRUE)$feature
  w <- pairs %>% mutate(v = 1L) %>% pivot_wider(names_from = feature, values_from = v, values_fill = 0L)
  tibble(sample = universe) %>% left_join(w, by = "sample") %>%
    mutate(across(-sample, ~ replace_na(.x, 0L))) %>% select(sample, any_of(ord))
}

#' Per-genome summary (CONTRACT *_genome_summary.tsv); classes merged as in amrplots count_classes()
genome_summary <- function(h, universe) {
  grp <- c(carbapenem = "beta-lactam", cephalosporin = "beta-lactam", lincosamide = "MLS", macrolide = "MLS", streptogramin = "MLS")
  cl <- h %>% separate_rows(drug_class, sep = ";") %>% filter(drug_class != "") %>%
    mutate(g = ifelse(drug_class %in% names(grp), grp[drug_class], drug_class)) %>%
    filter(!g %in% c("other", "efflux-multidrug"))
  s <- h %>% group_by(sample) %>% summarise(n_hits = n(), n_genes = n_distinct(gene),
                                            genes = paste(sort(unique(gene)), collapse = ";"), .groups = "drop")
  c2 <- cl %>% group_by(sample) %>% summarise(n_classes = n_distinct(g), classes = paste(sort(unique(drug_class)), collapse = ";"), .groups = "drop")
  tibble(sample = universe) %>% left_join(s, by = "sample") %>% left_join(c2, by = "sample") %>%
    mutate(across(c(n_hits, n_genes, n_classes), ~ replace_na(.x, 0L)), multidrug_3plus = n_classes >= 3) %>%
    select(sample, n_hits, n_genes, n_classes, classes, genes, multidrug_3plus)
}

#' Write hits, presence matrices and genome summary of one tool
write_tool <- function(h, universe, dir, prefix) {
  write_contract(h, file.path(dir, paste0(prefix, "_hits.tsv")))
  p <- filter(h, passes_filter)
  write_contract(presence_matrix(transmute(p, sample, feature = gene), universe), file.path(dir, paste0(prefix, "_presence.tsv")))
  write_contract(presence_matrix(p %>% separate_rows(drug_class, sep = ";") %>% transmute(sample, feature = drug_class), universe),
                 file.path(dir, paste0(prefix, "_class_presence.tsv")))
  write_contract(genome_summary(p, universe), file.path(dir, paste0(prefix, "_genome_summary.tsv")))
}

num <- function(x) suppressWarnings(as.numeric(x))

#' qc_summary.tsv and candidates.tsv from reported metadata (CONTRACT tier rules and default thresholds)
qc_tables <- function(md) {
  q <- md %>% transmute(
    sample = requested, species, species_key = gsub("[^A-Za-z0-9]+", "_", species),
    level = ncbi_assembly_level,
    completeness = coalesce(num(ncbi_checkm_completeness), num(bvbrc_checkm_completeness)),
    contamination = coalesce(num(ncbi_checkm_contamination), num(bvbrc_checkm_contamination)),
    checkm_src = case_when(!is.na(num(ncbi_checkm_completeness)) ~ "ncbi", !is.na(num(bvbrc_checkm_completeness)) ~ "bvbrc", TRUE ~ ""),
    n_contigs = coalesce(num(ncbi_contigs), num(bvbrc_contigs)), n50 = coalesce(num(ncbi_contig_n50), num(bvbrc_contig_n50)),
    length = coalesce(num(ncbi_total_length), num(bvbrc_genome_length)), gc = coalesce(num(ncbi_gc_percent), num(bvbrc_gc_content)),
    ani_status = ncbi_ani_status) %>%
    group_by(species) %>% mutate(length_ratio = round(length / median(length, na.rm = TRUE), 4),
                                 gc_delta = round(gc - median(gc, na.rm = TRUE), 3)) %>% ungroup()
  tier_reason <- function(r) {
    with(r, case_when(
      ani_status %in% "Failed" ~ "ani_failed",
      level %in% c("Complete Genome", "Chromosome") ~ "complete_level",
      !is.na(completeness) & completeness >= 95 & contamination <= 2 & n_contigs <= 200 ~ "high_checkm",
      !is.na(completeness) & completeness >= 90 & contamination <= 5 & n_contigs <= 500 & n50 >= 20000 ~ "medium_high_checkm",
      is.na(completeness) ~ "no_checkm", TRUE ~ "below_medium_high"))
  }
  q$tier_reason <- tier_reason(q)
  q$tier <- c(ani_failed = "excluded", complete_level = "high", high_checkm = "high", medium_high_checkm = "medium_high",
              no_checkm = "unassessed", below_medium_high = "low")[q$tier_reason]
  fr <- with(q, cbind(
    completeness = !is.na(completeness) & completeness < 90, contamination = !is.na(contamination) & contamination > 5,
    contigs = !is.na(n_contigs) & n_contigs > 500, n50 = !is.na(n50) & n50 < 20000,
    length = !is.na(length_ratio) & abs(length_ratio - 1) > 0.25, gc = !is.na(gc_delta) & abs(gc_delta) > 1.5,
    ani_failed = ani_status %in% "Failed", no_checkm = is.na(completeness)))
  q$fail_reasons <- apply(fr, 1, function(x) paste(colnames(fr)[x], collapse = ";"))
  qc <- q %>% transmute(sample, species, species_key, tier, checkm_source = ifelse(checkm_src == "", "none", "reported"),
                        completeness, contamination, n_contigs, n50, length, gc, n_fraction = NA_real_, length_ratio, gc_delta,
                        skani_ani = NA_real_, skani_af = NA_real_, skani_ref = NA_character_, ani_status,
                        qc_status = ifelse(fail_reasons == "", "pass", "fail"), fail_reasons)
  cand <- md %>% transmute(
    accession = requested, paired_accession = ncbi_paired_accession, sources = metadata_sources,
    organism = coalesce(ncbi_organism, bvbrc_genome_name), species, taxid = coalesce(ncbi_tax_id, bvbrc_taxon_id),
    strain = coalesce(ncbi_strain, bvbrc_strain), assembly_level = ncbi_assembly_level, assembly_status = ncbi_assembly_status,
    release_date = ncbi_release_date) %>%
    bind_cols(q %>% transmute(n_contigs, contig_n50 = n50, genome_length = length, gc_percent = gc,
                              checkm_completeness = completeness, checkm_contamination = contamination,
                              checkm_source = checkm_src, ani_status)) %>%
    mutate(atypical = FALSE, atypical_reasons = NA_character_, is_mag = FALSE,
           bvbrc_genome_id = md$bvbrc_genome_id, bvbrc_genome_quality = md$bvbrc_genome_quality,
           tier = q$tier, tier_reason = q$tier_reason, selected = TRUE)
  list(qc = qc, candidates = cand)
}

#' phenotypes_collapsed.tsv (CONTRACT columns) from a collapsed table and the raw BV-BRC rows (lab only)
phenotypes_table <- function(collapsed, raw) {
  lab <- raw %>% filter(evidence == "Laboratory Method") %>% count(requested, antibiotic, name = "n_records")
  if (is.null(collapsed)) {   # collapse here with the genotype_phenotype.py rule
    collapsed <- raw %>% filter(evidence == "Laboratory Method", !is.na(resistant_phenotype)) %>%
      group_by(requested, antibiotic) %>%
      summarise(resistant_phenotype = {
        s <- unique(resistant_phenotype)
        if (length(s) == 1) s else if (all(s %in% c("Intermediate", "Resistant", "Nonsusceptible")) && "Resistant" %in% s) "Resistant" else "conflict"
      }, .groups = "drop")
  }
  collapsed %>% left_join(lab, by = c("requested", "antibiotic")) %>%
    transmute(sample = requested, antibiotic, phenotype = resistant_phenotype, n_records)
}

# ------------------------------------------------------------------ geNomad
#' geNomad <prefix>_summary directories -> CONTRACT elements and genome summary
genomad_tables <- function(genomad_dir, fasta_dir) {
  sumdirs <- list.dirs(genomad_dir, recursive = TRUE) %>% keep(~ str_detect(.x, "_summary$"))
  runs <- map(sumdirs, function(sd) {
    prefix <- str_remove(basename(sd), "_summary$")
    sample <- str_extract(prefix, "GC[AF]_[0-9]+\\.[0-9]+")
    pl <- rd(file.path(sd, paste0(prefix, "_plasmid_summary.tsv")))
    vi <- rd(file.path(sd, paste0(prefix, "_virus_summary.tsv")))
    fa <- list.files(fasta_dir, paste0("^", prefix, "\\.(fna|fa|fasta)$"), full.names = TRUE)
    hdr <- if (length(fa)) { l <- grep("^>", readLines(fa[1]), value = TRUE)
      tibble(contig = str_remove(str_extract(l, "^>\\S+"), ">"), header = l) } else tibble(contig = character(), header = character())
    hdr <- hdr %>% mutate(replicon = case_when(str_detect(header, regex("plasmid", TRUE)) ~ str_extract(header, "(?<=plasmid )[^,]+"),
                                               str_detect(header, regex("chromosome", TRUE)) ~ "chromosome", TRUE ~ NA_character_))
    el <- bind_rows(
      pl %>% transmute(sample, element_id = seq_name, contig = seq_name, element_class = "plasmid", topology,
                       start = 1, end = num(length), length = num(length), score = plasmid_score, fdr, n_genes, n_hallmarks,
                       marker_enrichment, conjugation_genes, amr_genes, taxonomy = NA_character_),
      vi %>% transmute(sample, element_id = seq_name, contig = str_remove(seq_name, "\\|provirus.*$"),
                       element_class = ifelse(topology == "Provirus", "provirus", "virus"), topology,
                       start = ifelse(topology == "Provirus", num(str_extract(coordinates, "^[0-9]+")), 1),
                       end = ifelse(topology == "Provirus", num(str_extract(coordinates, "[0-9]+$")), num(length)),
                       length = num(length), score = virus_score, fdr, n_genes, n_hallmarks, marker_enrichment,
                       conjugation_genes = NA_character_, amr_genes = NA_character_, taxonomy)) %>%
      left_join(select(hdr, contig, replicon), by = "contig")
    el
  })
  el <- bind_rows(runs)
  gs <- el %>% group_by(sample) %>% summarise(
    n_plasmid = sum(element_class == "plasmid"), n_provirus = sum(element_class == "provirus"), n_virus = sum(element_class == "virus"),
    plasmid_bp = sum(length[element_class == "plasmid"]), provirus_bp = sum(length[element_class == "provirus"]),
    virus_bp = sum(length[element_class == "virus"]),
    n_conjugative_plasmids = sum(element_class == "plasmid" & !is.na(conjugation_genes)), status = "ok", .groups = "drop")
  list(elements = el, summary = gs)
}

#' CONTRACT amr_locations.tsv from passing hits and geNomad elements
amr_locations <- function(h, el) {
  whole <- el %>% filter(element_class != "provirus") %>% select(sample, contig, wclass = element_class, wid = element_id)
  pv <- el %>% filter(element_class == "provirus") %>% select(sample, contig, ps = start, pe = end, pid = element_id)
  h %>% filter(passes_filter) %>% mutate(start = num(start), end = num(end)) %>%
    left_join(whole, by = c("sample", "contig")) %>%
    left_join(pv, by = c("sample", "contig"), relationship = "many-to-many") %>%
    mutate(in_pv = !is.na(ps) & start <= pe & end >= ps) %>%
    group_by(sample, tool, gene, gene_key, drug_class, contig, start, end) %>%
    summarise(location = if (!is.na(first(wclass))) first(wclass) else if (any(in_pv)) "provirus" else "chromosome",
              element_id = if (!is.na(first(wclass))) first(wid) else if (any(in_pv)) first(pid[in_pv]) else NA_character_,
              .groups = "drop")
}

# ------------------------------------------------------------------ main
main <- function() {
  a <- parse_cli(commandArgs(trailingOnly = TRUE))
  here <- script_dir()
  out <- a$out %||% file.path(here, "fixtures")
  cmap <- rd(file.path(here, "drug_class_map_fixture.tsv"))
  aliases <- rd(file.path(here, "gene_aliases_fixture.tsv"))

  # ---- S. pneumoniae (CARD) ----
  if (!is.null(a$`card-dir`)) {
    C <- a$`card-dir`; o <- file.path(out, "spn")
    files <- list.files(file.path(C, "results"), "\\.rgi\\.txt$", full.names = TRUE)
    universe <- sub("\\.rgi\\.txt$", "", basename(files))
    n_max <- as.integer(a$`max-genomes`)
    if (n_max > 0 && n_max < length(universe)) {
      set.seed(as.integer(a$seed)); keep <- sort(sample(seq_along(universe), n_max))
      files <- files[keep]; universe <- universe[keep]
    }
    message(sprintf("spn: %d genomes", length(universe)))
    md <- rd(file.path(C, "metadata", "metadata.tsv")) %>% filter(requested %in% universe)
    write_contract(md, file.path(o, "metadata", "metadata.tsv"))
    ph <- phenotypes_table(rd(file.path(C, "genotype_phenotype", "phenotypes_collapsed.tsv")),
                           rd(file.path(C, "metadata", "bvbrc_amr_phenotypes.tsv"))) %>% filter(sample %in% universe)
    write_contract(ph, file.path(o, "metadata", "phenotypes_collapsed.tsv"))
    qt <- qc_tables(md)
    write_contract(qt$candidates, file.path(o, "discover", "candidates.tsv"))
    write_contract(qt$qc, file.path(o, "qc", "qc_summary.tsv"))
    write_contract(qt$qc %>% filter(qc_status == "pass") %>% select(sample, species, species_key), file.path(o, "qc", "qc_pass.tsv"))
    af <- rd(file.path(C, "analysis_amrfinder", "hits_filtered.tsv")) %>% filter(Name %in% universe)
    write_tool(amrfinder_to_hits(af, cmap, aliases), universe, file.path(o, "amrfinder"), "amrfinder")
    rg <- rgi_to_hits(files, cmap, aliases, a$`variant-genus`, num(a$`min-identity`), num(a$`min-coverage`))
    write_tool(rg, universe, file.path(o, "rgi"), "rgi")
  }

  # ---- Klebsiella pneumoniae (mobile) ----
  if (!is.null(a$`mobile-dir`)) {
    M <- a$`mobile-dir`; o <- file.path(out, "kpn")
    gt <- genomad_tables(file.path(M, "genomead_output"), M)
    universe <- unique(gt$elements$sample)
    message(sprintf("kpn: %d genomes", length(universe)))
    md <- rd(file.path(M, "analysis", "metadata", "metadata.tsv")) %>% filter(requested %in% universe)
    write_contract(md, file.path(o, "metadata", "metadata.tsv"))
    ph <- phenotypes_table(NULL, rd(file.path(M, "analysis", "metadata", "bvbrc_amr_phenotypes.tsv"))) %>% filter(sample %in% universe)
    write_contract(ph, file.path(o, "metadata", "phenotypes_collapsed.tsv"))
    qt <- qc_tables(md)
    write_contract(qt$candidates, file.path(o, "discover", "candidates.tsv"))
    write_contract(qt$qc, file.path(o, "qc", "qc_summary.tsv"))
    write_contract(qt$qc %>% filter(qc_status == "pass") %>% select(sample, species, species_key), file.path(o, "qc", "qc_pass.tsv"))
    af <- map_dfr(list.files(file.path(M, "analysis"), "\\.amrfinder\\.tsv$", full.names = TRUE), rd)
    h <- amrfinder_to_hits(af, cmap, aliases)
    write_tool(h, universe, file.path(o, "amrfinder"), "amrfinder")
    write_contract(gt$elements, file.path(o, "genomad", "genomad_elements.tsv"))
    write_contract(gt$summary, file.path(o, "genomad", "genomad_genome_summary.tsv"))
    write_contract(amr_locations(h, gt$elements), file.path(o, "mge_amr", "amr_locations.tsv"))
  }
}

if (sys.nframe() == 0L) main()
