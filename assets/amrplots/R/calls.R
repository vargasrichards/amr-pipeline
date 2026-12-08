# calls.R - isolates processed at each pipeline stage, and per-isolate S/R calls per antibiotic: the laboratory
# phenotype where one is known, otherwise the genotypic prediction (genotype state with a marker = R).
#
# Genotype states come from genotype_states() (one row per source x sample x drug, logical `marker`); this file
# adds no genotype -> phenotype rules of its own.

#' Display order and colours of S/R calls (lab = measured, predicted = genotype)
CALL_LEVELS <- c("R (lab)", "R (predicted)", "I/NS (lab)", "S (predicted)", "S (lab)")
CALL_COLOURS <- c(`R (lab)` = "#a50f15", `R (predicted)` = "#fb6a4a", `I/NS (lab)` = "#fdae6b",
                  `S (predicted)` = "#9ecae1", `S (lab)` = "#08519c")

#' Isolates reaching each pipeline stage
#'
#' Stages without their table are omitted. Discovery counts one assembly per BioSample (rows of candidates.tsv
#' without `duplicate_of`); annotation stages count the genomes in each tool's presence matrix (failed runs appear
#' there as all-zero rows, see the tool status tables); geNomad counts genomes with status ok; PopPUNK counts
#' genomes with a lineage; Gubbins counts genomes in clusters that produced a Gubbins output.
#' @param d load_outdir() result
#' @return tibble stage, n, step (retrieval | annotation | population) in pipeline order; NULL if empty
isolate_funnel <- function(d) {
  rows <- list()
  add <- function(stage, n, step) rows[[length(rows) + 1]] <<- tibble::tibble(stage = stage, n = as.numeric(n), step = step)
  cand <- d$candidates
  if (has_rows(cand)) {
    uniq <- if ("duplicate_of" %in% names(cand)) cand[is.na(cand$duplicate_of) | cand$duplicate_of == "", ] else cand
    add("Discovered", nrow(uniq), "retrieval")
    if ("selected" %in% names(cand)) add("Selected", sum(cand$selected, na.rm = TRUE), "retrieval")
  }
  if (has_rows(d$qc)) {
    add("Downloaded", nrow(d$qc), "retrieval")
    add("QC pass", sum(d$qc$qc_status == "pass", na.rm = TRUE), "retrieval")
  }
  for (t in intersect(rev(TOOLS), c(names(d$presence), names(d$class_presence), names(d$hits)))) {
    u <- tool_universe(d, t)
    if (length(u)) add(t, length(u), "annotation")
  }
  gs <- d$genomad_summary
  if (has_rows(gs)) add("geNomad", sum(is.na(gs$status) | gs$status == "ok"), "annotation")
  lin <- d$lineages
  if (has_rows(lin)) add("PopPUNK lineage", sum(!is.na(lin$lineage)), "population")
  gub <- d$gubbins
  if (!is.null(gub) && has_rows(gub$stats)) {
    tips <- gub$stats %>% dplyr::filter(is_tip) %>% dplyr::distinct(cluster, node)
    add("Gubbins", nrow(tips), "population")
  }
  if (!length(rows)) return(NULL)
  dplyr::bind_rows(rows)
}

#' Panel: isolates per pipeline stage (pipeline order top to bottom); log axis when counts span > 20-fold, so a
#' pilot run stays readable next to the discovered total
#' @param f isolate_funnel() output
#' @return ggplot or NULL (skip)
plot_isolate_funnel <- function(f) {
  if (!has_rows(f)) return(skip_figure("isolates_resistance (stages)", "no candidates, QC or annotation tables"))
  f <- dplyr::filter(f, n > 0)
  wide <- max(f$n) / min(f$n) > 20   # log axis only when counts span > 20-fold (e.g. discovered vs a pilot run)
  f <- dplyr::mutate(f, stage = factor(stage, rev(unique(stage))),
                     step = factor(step, c("retrieval", "annotation", "population")))
  ggplot2::ggplot(f, ggplot2::aes(n, stage, fill = step)) + ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = scales::comma(n)), hjust = -0.1, size = 2.2) +
    ggplot2::scale_fill_manual(values = c(retrieval = "grey60", annotation = "#1f6f8b", population = "#c07a1e"),
                               labels = stringr::str_to_sentence, name = NULL, drop = TRUE) +
    (if (wide) ggplot2::scale_x_log10(labels = scales::label_comma(), expand = ggplot2::expansion(c(0, 0.35)))
     else ggplot2::scale_x_continuous(labels = scales::label_comma(), expand = ggplot2::expansion(c(0, 0.25)))) +
    ggplot2::labs(x = if (wide) "Isolates (log scale)" else "Isolates", y = NULL) + theme_amr() +
    ggplot2::theme(legend.position = "bottom", legend.justification = "left")
}

#' Laboratory phenotype -> call ("R", "I/NS", "S"); conflicts and unknown values -> NA
#' @param x phenotype strings (Resistant, Intermediate, Susceptible, Nonsusceptible, ...)
lab_call <- function(x) {
  x <- tolower(x)
  dplyr::case_when(x == "resistant" ~ "R", x %in% c("intermediate", "nonsusceptible", "non-susceptible") ~ "I/NS",
                   x %in% c("susceptible", "susceptible-dose dependent") ~ "S", TRUE ~ NA_character_)
}

#' Per-isolate S/R call per source and antibiotic: lab phenotype if known, else genotype prediction
#' @param states genotype_states() result (columns tool or source, sample, drug, marker)
#' @param pheno read_phenotypes() result or NULL
#' @return tibble source, sample, drug, lab (R | I/NS | S | NA), predicted (R | S), call, basis (lab | predicted),
#'   call_label (one of CALL_LEVELS); NULL if no states
resistance_calls <- function(states, pheno = NULL) {
  if (!has_rows(states)) return(NULL)
  if (!"source" %in% names(states)) states <- dplyr::rename(states, source = tool)
  st <- states %>% dplyr::group_by(source, sample, drug) %>%
    dplyr::summarise(marker = any(marker), .groups = "drop") %>%
    dplyr::mutate(predicted = ifelse(marker, "R", "S"))
  lab <- if (has_rows(pheno)) pheno %>% dplyr::transmute(sample, drug = antibiotic, lab = lab_call(phenotype)) %>%
    dplyr::filter(!is.na(lab)) %>% dplyr::distinct(sample, drug, .keep_all = TRUE) else
    tibble::tibble(sample = character(), drug = character(), lab = character())
  st %>% dplyr::left_join(lab, by = c("sample", "drug")) %>%
    dplyr::mutate(basis = ifelse(is.na(lab), "predicted", "lab"), call = dplyr::coalesce(lab, predicted),
                  call_label = sprintf("%s (%s)", call, basis)) %>%
    dplyr::select(source, sample, drug, lab, predicted, call, basis, call_label)
}

#' Counts of calls per source x antibiotic x call label
#' @param calls resistance_calls() output
#' @return tibble source, drug, call_label, n, n_total, pct
call_counts <- function(calls) {
  if (!has_rows(calls)) return(NULL)
  calls %>% dplyr::count(source, drug, call_label) %>% dplyr::group_by(source, drug) %>%
    dplyr::mutate(n_total = sum(n), pct = 100 * n / n_total) %>% dplyr::ungroup()
}

#' Panel: S/R calls per antibiotic (rows) and genotype source (facets), lab and predicted calls stacked
#' @param cnt call_counts() output; @param ab read_antibiotics() table (labels) or NULL
#' @return ggplot or NULL (skip)
plot_resistance_calls <- function(cnt, ab = NULL) {
  if (!has_rows(cnt)) return(skip_figure("isolates_resistance (calls)", "no genotype states"))
  lab_of <- function(x) if (is.null(ab)) stringr::str_to_sentence(x) else drug_labels(x, ab)
  ord <- cnt %>% dplyr::filter(startsWith(call_label, "R")) %>% dplyr::group_by(drug) %>%
    dplyr::summarise(r = sum(n) / max(n_total), .groups = "drop")
  drugs <- unique(cnt$drug)
  ord <- dplyr::left_join(tibble::tibble(drug = drugs), ord, by = "drug") %>% dplyr::mutate(r = tidyr::replace_na(r, 0)) %>%
    dplyr::arrange(r) %>% dplyr::pull(drug)
  d <- cnt %>% dplyr::mutate(drug = factor(drug, ord), call_label = factor(call_label, rev(CALL_LEVELS)))
  ggplot2::ggplot(d, ggplot2::aes(n, drug, fill = call_label)) + ggplot2::geom_col(width = 0.75) +
    ggplot2::facet_wrap(~ source, nrow = 1, scales = "free_x") +
    ggplot2::scale_fill_manual(values = CALL_COLOURS, breaks = intersect(CALL_LEVELS, as.character(d$call_label)), name = NULL) +
    ggplot2::scale_y_discrete(labels = lab_of) +
    ggplot2::scale_x_continuous(labels = scales::label_comma(), expand = ggplot2::expansion(c(0, 0.04))) +
    ggplot2::labs(x = "Isolates", y = NULL) + theme_amr() +
    ggplot2::theme(legend.position = "bottom", legend.justification = "left")
}

#' Figure: isolates per pipeline stage (A) and S/R calls per antibiotic (B)
#' @param d load_outdir() result; @param cnt call_counts() output (or NULL); @param ab antibiotics table
#' @return patchwork or NULL (skip)
plot_isolates_resistance <- function(d, cnt, ab = NULL) {
  p <- combine_panels(list(plot_isolate_funnel(isolate_funnel(d)), plot_resistance_calls(cnt, ab)),
                      ncol = 2, widths = c(1, 2.2))
  if (is.null(p)) return(skip_figure("isolates_resistance", "no stage counts or genotype states"))
  p
}

#' Antibiotics with at least `min_n` laboratory S/I/R calls, most tested first
#' @param pheno read_phenotypes() result; @param min_n minimum calls; @param max_drugs cap
tested_drugs <- function(pheno, min_n = 10, max_drugs = 12) {
  if (!has_rows(pheno)) return(character())
  pheno %>% dplyr::filter(!is.na(lab_call(phenotype))) %>% dplyr::count(antibiotic, sort = TRUE) %>%
    dplyr::filter(n >= min_n) %>% utils::head(max_drugs) %>% dplyr::pull(antibiotic)
}

#' One antibiotic per drug class called in any genome (first listed in antibiotics.tsv), for runs without
#' enough laboratory phenotypes; efflux-multidrug and other are skipped
#' @param cps named list of class presence matrices; @param ab read_antibiotics() table
representative_drugs <- function(cps, ab) {
  if (!length(cps)) return(character())
  present <- unique(unlist(lapply(cps, function(m) { cols <- setdiff(names(m), "sample"); cols[colSums(m[cols]) > 0] })))
  present <- setdiff(present, c("efflux-multidrug", "other"))
  first_for <- function(cl) { i <- which(vapply(strsplit(ab$drug_class, ";", fixed = TRUE), function(x) cl %in% x, TRUE)); if (length(i)) ab$antibiotic[i[1]] else NA_character_ }
  unique(stats::na.omit(vapply(present, first_for, "")))
}

#' Antibiotics shown in the S/R-call figure: those compared with the laboratory, those with >= min_n lab calls,
#' the CDC PBP antibiotics, or (none of these) one representative per drug class called; at most `max_drugs`,
#' most lab-tested first
#' @param d load_outdir() result; @param ab antibiotics; @param chosen choose_drugs() result
#' @param pbp_drugs CDC PBP antibiotics; @param min_n minimum lab calls; @param max_drugs cap
call_drugs <- function(d, ab, chosen = character(), pbp_drugs = character(), min_n = 10, max_drugs = 12) {
  pool <- unique(c(chosen, tested_drugs(d$phenotypes, min_n, max_drugs), pbp_drugs))
  if (!length(pool)) pool <- representative_drugs(d$class_presence, ab)   # no (or too few) lab phenotypes
  utils::head(pool, max_drugs)
}
