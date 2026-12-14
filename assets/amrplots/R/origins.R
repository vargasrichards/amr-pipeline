# origins.R - putative origin of each resistance determinant: the TYPE OF GENETIC CHANGE behind it.
#
# Resistance arises in two broadly different ways, and the pipeline already records enough to tell them
# apart without any new tool:
#   * a point mutation in a resident gene (AMRFinderPlus POINT, RGI protein-variant / rRNA models). The
#     standardised hit tables carry this as `mechanism` = "point" or "rrna" (docs/CONTRACT.md).
#   * an acquired gene, i.e. horizontal transfer. `mechanism` = "gene". Whether a mobile element carries it
#     comes from mge_amr/amr_locations.tsv (`location` = chromosome | plasmid | provirus | virus), which is
#     geNomad's call on the contig the hit sits on (--run_genomad --run_mge_amr).
#
# So the origin is a join, not an inference of our own, and the honest labels keep the uncertainty visible:
# "Acquired gene (no MGE)" means geNomad called no element on that contig, NOT that the gene is native, and
# "Acquired gene (location unknown)" means geNomad was not run at all. Neither is evidence against transfer;
# an acquired AMR gene is horizontally acquired whether or not its vehicle is still detectable.
#
# Intrinsic hits never reach here: they fail `passes_filter` (scope "intrinsic") and read_hits() drops them,
# which is the same universe the rest of the report plots.
#
# Two granularities are produced:
#   hit_origins()      one row per hit, with `origin` in ORIGIN_LEVELS - the figure and table.
#   drug_origin_mix()  one row per genome x antibiotic, with `origin_mix` in ORIGIN_MIX_LEVELS - what the
#                      tree panels annotate, because a genome can carry a mutation AND an acquired gene for
#                      the same drug, and which of those happened is the interesting part.

#' Origin of a single determinant (the type of genetic change)
ORIGIN_LEVELS <- c("Point mutation", "Plasmid", "Prophage",
                   "Acquired gene (no MGE)", "Acquired gene (location unknown)")

#' Colours: mutations in one hue, horizontally acquired genes in another (mobile ones strongest)
ORIGIN_COLOURS <- c(`Point mutation` = "#2c7fb8",
                    `Plasmid` = "#a50f15",
                    `Prophage` = "#dd3497",
                    `Acquired gene (no MGE)` = "#fb6a4a",
                    `Acquired gene (location unknown)` = "grey70")

#' Origin of a genome's resistance to one drug, where several determinants can combine
ORIGIN_MIX_LEVELS <- c("Mutation", "Acquired gene", "Mobile element", "Mutation + acquisition",
                       "No determinant")

ORIGIN_MIX_COLOURS <- c(`Mutation` = "#2c7fb8", `Acquired gene` = "#fb6a4a", `Mobile element` = "#a50f15",
                        `Mutation + acquisition` = "#6a51a3", `No determinant` = "grey88")

#' Classify every AMR hit by the type of genetic change behind it
#'
#' `locations` is joined on whatever of sample/gene_key/contig/start both tables share, so a genome with two
#' copies of a gene on different contigs keeps a location each; with only sample+gene_key available the first
#' location of that gene in that genome is used. A hit with no location row keeps `location` NA, which is
#' what separates "no MGE detected" from "geNomad not run".
#' @param hits one tool's standardised hits (read_hits(); passing hits only)
#' @param locations read_amr_locations() output or NULL
#' @return `hits` plus `location` and `origin` (factor, ORIGIN_LEVELS); NULL when there are no hits
hit_origins <- function(hits, locations = NULL) {
  if (!has_rows(hits)) return(NULL)
  h <- hits
  if (!"mechanism" %in% names(h)) h$mechanism <- NA_character_
  if ("location" %in% names(h)) h$location <- NULL
  keys <- character()
  if (has_rows(locations) && "location" %in% names(locations)) {
    keys <- intersect(c("sample", "gene_key", "contig", "start"), intersect(names(h), names(locations)))
    if (length(keys) >= 2) {
      loc <- locations %>%
        dplyr::select(dplyr::all_of(keys), location) %>%
        dplyr::filter(!is.na(location), location != "") %>%
        dplyr::distinct(dplyr::across(dplyr::all_of(keys)), .keep_all = TRUE)
      h <- dplyr::left_join(h, loc, by = keys)
    } else {
      keys <- character()
    }
  }
  if (!"location" %in% names(h)) h$location <- NA_character_
  mech <- tolower(tidyr::replace_na(as.character(h$mechanism), ""))
  lc <- tolower(tidyr::replace_na(as.character(h$location), ""))
  origin <- dplyr::case_when(
    mech %in% c("point", "rrna") ~ "Point mutation",
    lc == "plasmid" ~ "Plasmid",
    lc %in% c("provirus", "virus") ~ "Prophage",
    lc == "chromosome" ~ "Acquired gene (no MGE)",
    TRUE ~ "Acquired gene (location unknown)")
  dplyr::mutate(h, origin = factor(origin, ORIGIN_LEVELS))
}

#' Split the `;`-separated drug_class of a hit table into one row per class
#' @param x a table with a drug_class column
#' @return the table with one harmonised class per row (blank classes dropped)
explode_drug_class <- function(x) {
  if (!has_rows(x) || !"drug_class" %in% names(x)) return(NULL)
  x %>%
    dplyr::mutate(drug_class = tidyr::replace_na(as.character(drug_class), "")) %>%
    tidyr::separate_rows(drug_class, sep = ";") %>%
    dplyr::mutate(drug_class = trimws(drug_class)) %>%
    dplyr::filter(nzchar(drug_class))
}

#' Origins per drug class: how the resistance to each class arose across the collection
#' @param ho hit_origins() output; @param min_genomes classes with fewer carrying genomes are dropped
#' @return tibble drug_class, origin, n_hits, n_genomes, n_genomes_class, pct_hits; NULL when nothing is left
origin_by_class <- function(ho, min_genomes = 1) {
  x <- explode_drug_class(ho)
  if (!has_rows(x)) return(NULL)
  tot <- x %>% dplyr::group_by(drug_class) %>%
    dplyr::summarise(n_genomes_class = dplyr::n_distinct(sample), .groups = "drop")
  x %>% dplyr::group_by(drug_class, origin, .drop = FALSE) %>%
    dplyr::summarise(n_hits = dplyr::n(), n_genomes = dplyr::n_distinct(sample), .groups = "drop") %>%
    dplyr::filter(n_hits > 0) %>%
    dplyr::left_join(tot, by = "drug_class") %>%
    dplyr::filter(n_genomes_class >= min_genomes) %>%
    dplyr::group_by(drug_class) %>%
    dplyr::mutate(pct_hits = round(100 * n_hits / sum(n_hits), 2)) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(dplyr::desc(n_genomes_class), drug_class, origin)
}

#' Figure: the type of genetic change behind the resistance to each drug class
#' @param oc origin_by_class() output; @param top_n drug classes drawn (most genomes first)
#' @return ggplot or NULL (skip)
plot_resistance_origins <- function(oc, top_n = 14) {
  if (!has_rows(oc)) return(skip_figure("resistance_origins", "no AMR hit to classify"))
  keep <- oc %>% dplyr::distinct(drug_class, n_genomes_class) %>%
    dplyr::arrange(dplyr::desc(n_genomes_class)) %>% utils::head(top_n)
  d <- oc %>% dplyr::filter(drug_class %in% keep$drug_class) %>%
    dplyr::mutate(drug_class = factor(drug_class, rev(keep$drug_class)),
                  origin = factor(as.character(origin), ORIGIN_LEVELS))
  lab <- stats::setNames(sprintf("%s (%d)", keep$drug_class, keep$n_genomes_class), keep$drug_class)
  ggplot2::ggplot(d, ggplot2::aes(pct_hits, drug_class, fill = origin)) +
    ggplot2::geom_col(width = 0.75) +
    ggplot2::scale_fill_manual(values = ORIGIN_COLOURS, name = NULL, drop = FALSE) +
    ggplot2::scale_y_discrete(labels = lab) +
    ggplot2::scale_x_continuous(expand = c(0, 0), limits = c(0, 100.01)) +
    ggplot2::labs(x = "Determinants (%)", y = NULL) + theme_amr() +
    ggplot2::theme(legend.position = "right", legend.key.size = grid::unit(7, "pt"))
}

#' How many drug classes each genome carries a determinant for
#' @param cp a `*_class_presence.tsv` matrix (sample + one 0/1 column per class)
#' @return tibble sample, n_classes; NULL when absent
class_counts <- function(cp) {
  if (!has_rows(cp) || !"sample" %in% names(cp)) return(NULL)
  m <- cp[, setdiff(names(cp), "sample"), drop = FALSE]
  if (!ncol(m)) return(NULL)
  m[] <- lapply(m, function(v) as.numeric(v) > 0)
  tibble::tibble(sample = as.character(cp$sample),
                 n_classes = as.integer(rowSums(as.matrix(m), na.rm = TRUE)))
}

#' Which kinds of genetic change give a genome its resistance to each antibiotic
#'
#' An antibiotic is mapped to its harmonised drug class through the antibiotics table, and the genome's
#' determinants for that class are pooled: a point mutation and an acquired gene for the same drug give
#' "Mutation + acquisition", which a single-label scheme would hide.
#' @param ho hit_origins() output; @param ab antibiotics table (antibiotic, drug_class)
#' @param drugs antibiotics wanted (NULL = every antibiotic of the table with a class)
#' @param samples genome universe: samples with no determinant get "No determinant" (NULL = only carriers)
#' @return tibble sample, drug, drug_class, origin_mix (factor, ORIGIN_MIX_LEVELS); NULL when not derivable
drug_origin_mix <- function(ho, ab, drugs = NULL, samples = NULL) {
  if (!has_rows(ho) || !has_rows(ab) || !all(c("antibiotic", "drug_class") %in% names(ab))) return(NULL)
  map <- ab %>% dplyr::transmute(drug = as.character(antibiotic), drug_class = trimws(as.character(drug_class))) %>%
    dplyr::filter(nzchar(drug_class)) %>% dplyr::distinct()
  if (length(drugs)) map <- dplyr::filter(map, drug %in% drugs)
  if (!has_rows(map)) return(NULL)
  x <- explode_drug_class(ho)
  if (!has_rows(x)) return(NULL)
  per <- x %>% dplyr::group_by(sample, drug_class) %>%
    dplyr::summarise(mut = any(as.character(origin) == "Point mutation"),
                     mob = any(as.character(origin) %in% c("Plasmid", "Prophage")),
                     acq = any(as.character(origin) %in% c("Acquired gene (no MGE)",
                                                           "Acquired gene (location unknown)")),
                     .groups = "drop") %>%
    dplyr::mutate(origin_mix = dplyr::case_when(mut & (mob | acq) ~ "Mutation + acquisition",
                                                mob ~ "Mobile element",
                                                acq ~ "Acquired gene",
                                                mut ~ "Mutation",
                                                TRUE ~ "No determinant"))
  out <- dplyr::inner_join(map, dplyr::select(per, sample, drug_class, origin_mix),
                           by = "drug_class", relationship = "many-to-many")
  if (length(samples)) {
    grid <- tidyr::expand_grid(sample = unique(as.character(samples)), map)
    out <- grid %>% dplyr::left_join(dplyr::select(out, sample, drug, origin_mix), by = c("sample", "drug")) %>%
      dplyr::mutate(origin_mix = tidyr::replace_na(origin_mix, "No determinant"))
  }
  out %>% dplyr::transmute(sample = as.character(sample), drug, drug_class,
                           origin_mix = factor(origin_mix, ORIGIN_MIX_LEVELS)) %>%
    dplyr::distinct(sample, drug, .keep_all = TRUE) %>%
    dplyr::arrange(drug, sample)
}

#' Short label for a drug-class burden bar's header
#' @param mx largest class count on the tree
class_bar_header <- function(mx) sprintf("Classes (0-%d)", max(1L, as.integer(mx)))

#' Putative origin of each phyloAMR gain event: how the resistance that event represents arose
#'
#' phyloAMR says WHERE on the tree resistance appeared (a phylogenetic cluster = one gain that then spread,
#' a singleton = an independent emergence); this says WHAT KIND of change it was, by pooling the determinants
#' of the tips the event covers. An event whose tips disagree is reported as "Mixed", which is real signal:
#' the same phenotype reached by different routes inside one clade.
#' @param pac read_phyloamr_clusters() output (phylo_cluster, drug, sample, asr_cluster)
#' @param om drug_origin_mix() output
#' @return tibble phylo_cluster, drug, asr_cluster, kind, n_tips, origin, n_origins; NULL when not derivable
gain_event_origins <- function(pac, om) {
  if (!has_rows(pac) || !has_rows(om)) return(NULL)
  x <- dplyr::inner_join(pac, dplyr::select(om, sample, drug, origin_mix), by = c("sample", "drug"))
  x <- dplyr::filter(x, as.character(origin_mix) != "No determinant")
  if (!has_rows(x)) return(NULL)
  x %>% dplyr::group_by(phylo_cluster, drug, asr_cluster) %>%
    dplyr::summarise(n_tips = dplyr::n(),
                     n_origins = dplyr::n_distinct(as.character(origin_mix)),
                     origin = if (dplyr::n_distinct(as.character(origin_mix)) == 1)
                       as.character(origin_mix)[1] else "Mixed",
                     .groups = "drop") %>%
    dplyr::mutate(kind = dplyr::case_when(grepl("^cluster_", asr_cluster) ~ "clade",
                                          asr_cluster == "singleton" ~ "emergence",
                                          TRUE ~ "background")) %>%
    dplyr::select(phylo_cluster, drug, asr_cluster, kind, n_tips, origin, n_origins) %>%
    dplyr::arrange(drug, phylo_cluster, dplyr::desc(n_tips))
}
