# markers.R - per-genome genotype states for antibiotics, species-agnostic.
#
# Two sources of state definitions:
#   1. a per-species marker set, assets/marker_sets/<species_key>.tsv
#      (drug, tool, state, gene_regex, priority, colour[, marker]; grammar in assets/marker_sets/README.md);
#   2. otherwise default states from the harmonised drug_class column of the passing hits: a hit is a marker
#      for an antibiotic when its drug_class contains one of the antibiotic's classes (assets/amrplots/
#      antibiotics.tsv). The state of a genome is its most prevalent marker gene among the `top_k` most
#      prevalent ones, "Other gene" if it carries only rarer marker genes, else "No marker".
# Output of genotype_states(): one row per tool x sample x drug with state and logical `marker`.

NO_MARKER <- "No marker"
OTHER_GENE <- "Other gene"

#' Read the antibiotic -> label / drug-class table
#' @param path antibiotics.tsv (antibiotic, label, drug_class; drug_class is ;-separated)
#' @return tibble antibiotic (lower case), label, drug_class
read_antibiotics <- function(path) {
  readr::read_tsv(path, col_types = readr::cols(.default = "c"), progress = FALSE) %>%
    dplyr::mutate(antibiotic = tolower(antibiotic)) %>% dplyr::distinct(antibiotic, .keep_all = TRUE)
}

#' Display labels for antibiotics (falls back to sentence case of the name)
#' @param drugs antibiotic names; @param ab read_antibiotics() table
drug_labels <- function(drugs, ab) {
  lab <- ab$label[match(drugs, ab$antibiotic)]
  ifelse(is.na(lab), stringr::str_to_sentence(drugs), lab)
}

#' Read the marker set of a species, if one exists
#' @param dir marker-set directory (assets/marker_sets)
#' @param species species name or species key; NULL -> no marker set
#' @return tibble drug, tool, state, gene_regex, priority, colour, marker (logical); NULL if none
read_marker_set <- function(dir, species) {
  if (is.null(species) || is.na(species) || !nzchar(species) || is.null(dir)) return(NULL)
  f <- file.path(dir, paste0(species_key(species), ".tsv"))
  if (!file.exists(f)) { message("no marker set for ", species, " (", f, "); using drug_class defaults"); return(NULL) }
  ms <- readr::read_tsv(f, col_types = readr::cols(.default = "c"), progress = FALSE)
  need <- c("drug", "tool", "state", "gene_regex", "priority", "colour")
  miss <- setdiff(need, names(ms))
  if (length(miss)) stop("marker set ", f, " lacks columns: ", paste(miss, collapse = ", "))
  if (!"marker" %in% names(ms)) ms$marker <- "true"
  if (any(ms$state == NO_MARKER)) stop("marker set ", f, ": '", NO_MARKER, "' is implicit; remove it")
  ms %>% dplyr::mutate(drug = tolower(drug), priority = as.numeric(priority),
                       marker = is.na(marker) | as_bool(marker), row = dplyr::row_number())
}

#' Parse a gene_regex rule: optional "k/N:" prefix, then " & "-separated regex terms
#' @param rule character(1)
#' @return list(k = minimum number of matched terms, terms = character vector)
parse_rule <- function(rule) {
  k <- NA_integer_
  m <- regmatches(rule, regexec("^\\s*([0-9]+)/([0-9]+)\\s*:\\s*(.*)$", rule))[[1]]
  if (length(m)) { k <- as.integer(m[2]); rule <- m[4] }
  terms <- trimws(strsplit(rule, " & ", fixed = TRUE)[[1]])
  if (is.na(k)) k <- length(terms)
  list(k = k, terms = terms)
}

#' Samples whose genes satisfy a rule
#' @param genes tibble sample, gene (distinct passing hits of one tool)
#' @param rule gene_regex string
#' @return character vector of samples
samples_matching <- function(genes, rule) {
  r <- parse_rule(rule)
  ug <- unique(genes$gene)
  per_term <- lapply(r$terms, function(t) unique(genes$sample[genes$gene %in% ug[grepl(t, ug, perl = TRUE)]]))
  cnt <- table(unlist(per_term))
  names(cnt)[cnt >= r$k]
}

#' Genotype states of one tool from a marker set
#' @param genes tibble sample, gene (passing hits of the tool)
#' @param universe all samples analysed by the tool (including genomes without hits)
#' @param ms read_marker_set() result; @param tool tool name; @param drugs antibiotics to evaluate
#' @return tibble tool, sample, drug, state, marker
states_from_marker_set <- function(genes, universe, ms, tool, drugs) {
  purrr::map_dfr(drugs, function(d) {
    rules <- ms %>% dplyr::filter(drug == d, tool %in% c(!!tool, "any")) %>% dplyr::arrange(priority, row)
    st <- rep(NA_character_, length(universe)); mk <- rep(FALSE, length(universe))
    for (i in seq_len(nrow(rules))) {
      hit <- is.na(st) & universe %in% samples_matching(genes, rules$gene_regex[i])
      st[hit] <- rules$state[i]; mk[hit] <- rules$marker[i]
    }
    tibble::tibble(tool = tool, sample = universe, drug = d, state = dplyr::coalesce(st, NO_MARKER), marker = mk)
  })
}

#' TRUE for hits whose ;-separated drug_class shares a class with `classes`
#' @param drug_class hit drug_class strings; @param classes character vector of classes
class_match <- function(drug_class, classes) {
  purrr::map_lgl(strsplit(tidyr::replace_na(drug_class, ""), ";", fixed = TRUE), ~ any(.x %in% classes))
}

#' Short display name of a hit: the gene name, or "<gene> mutation" for point mutations
#' @param hits tibble with gene and mechanism
hit_label <- function(hits) {
  base <- ifelse(hits$mechanism %in% c("point", "rrna"), paste(sub("_.*$", "", hits$gene), "mutation"), hits$gene)
  shorten(base, 28)
}

#' Default genotype states of one tool from drug_class
#' @param hits passing hits of the tool (sample, gene, drug_class, mechanism)
#' @param universe all samples analysed by the tool
#' @param ab read_antibiotics() table; @param tool tool name; @param drugs antibiotics
#' @param top_k number of most prevalent genes kept as separate states
#' @return tibble tool, sample, drug, state, marker, rank (rank of the state for colouring)
states_from_drug_class <- function(hits, universe, ab, tool, drugs, top_k = 5) {
  purrr::map_dfr(drugs, function(d) {
    cls <- strsplit(ab$drug_class[match(d, ab$antibiotic)] %||% "", ";", fixed = TRUE)[[1]]
    h <- hits[class_match(hits$drug_class, cls), , drop = FALSE]
    out <- tibble::tibble(tool = tool, sample = universe, drug = d, state = NO_MARKER, marker = FALSE)
    if (!nrow(h)) return(out)
    g <- dplyr::distinct(dplyr::mutate(h, lab = hit_label(h)), sample, lab) %>% dplyr::filter(sample %in% universe)
    rank <- dplyr::count(g, lab, sort = TRUE)$lab
    top <- utils::head(rank, top_k)
    best <- g %>% dplyr::mutate(r = match(lab, top)) %>% dplyr::group_by(sample) %>%
      dplyr::summarise(state = if (all(is.na(r))) OTHER_GENE else top[min(r, na.rm = TRUE)], .groups = "drop")
    i <- match(out$sample, best$sample)
    out$state[!is.na(i)] <- best$state[i[!is.na(i)]]
    out$marker <- out$state != NO_MARKER
    out
  })
}

#' Genotype states for every tool x genome x drug
#' @param d load_outdir() result
#' @param drugs antibiotics (lower case)
#' @param ab read_antibiotics() table
#' @param ms read_marker_set() result or NULL (-> drug_class defaults)
#' @param top_k genes kept as separate states in default mode
#' @return tibble tool, sample, drug, state, marker
genotype_states <- function(d, drugs, ab, ms = NULL, top_k = 5) {
  purrr::map_dfr(intersect(TOOLS, names(d$hits)), function(tool) {
    hits <- d$hits[[tool]]; uni <- tool_universe(d, tool)
    if (!is.null(ms)) {
      states_from_marker_set(dplyr::distinct(hits, sample, gene), uni, ms, tool, intersect(drugs, ms$drug))
    } else {
      states_from_drug_class(hits, uni, ab, tool, drugs, top_k)
    }
  })
}

#' Antibiotics to compare with laboratory phenotypes
#'
#' With a marker set: its drugs, in file order. Otherwise: antibiotics with >= `min_res` lab-resistant
#' isolates and a known drug class, most-resistant first (at most `max_drugs`).
#' @param pheno read_phenotypes() result (may be NULL); @param ab read_antibiotics() table
#' @param ms marker set or NULL; @param min_res minimum resistant isolates; @param max_drugs cap
#' @return character vector of antibiotics
choose_drugs <- function(pheno, ab, ms = NULL, min_res = 5, max_drugs = 8) {
  if (!is.null(ms)) return(unique(ms$drug))
  if (!has_rows(pheno)) return(character())
  pheno %>% dplyr::filter(phenotype == "Resistant", antibiotic %in% ab$antibiotic) %>%
    dplyr::count(antibiotic, sort = TRUE) %>% dplyr::filter(n >= min_res) %>%
    utils::head(max_drugs) %>% dplyr::pull(antibiotic)
}

#' Colour per genotype state
#'
#' Marker-set states take the file's colours (file order); default states get a sequential hue family per
#' drug (darker = more prevalent); "Other gene" is grey50 and "No marker" grey85.
#' @param states genotype_states() result; @param ms marker set or NULL
#' @return named character vector (names = states, in legend order)
state_colours <- function(states, ms = NULL) {
  if (!is.null(ms)) {
    cols <- ms %>% dplyr::arrange(factor(drug, unique(drug)), priority, row) %>% dplyr::distinct(state, .keep_all = TRUE)
    v <- stats::setNames(cols$colour, cols$state)
  } else {
    fam <- list(c("#08306b", "#c6dbef"), c("#7f2704", "#fdd0a2"), c("#3f007d", "#dadaeb"), c("#00441b", "#c7e9c0"),
                c("#67000d", "#fcbba1"), c("#014636", "#d0f0ea"), c("#49006a", "#fcc5c0"), c("#252525", "#d9d9d9"))
    v <- character()
    drugs <- unique(states$drug)
    for (i in seq_along(drugs)) {
      s <- states %>% dplyr::filter(drug == drugs[i], !state %in% c(NO_MARKER, OTHER_GENE), !state %in% names(v)) %>%
        dplyr::count(state, sort = TRUE) %>% dplyr::pull(state)
      if (length(s)) v <- c(v, stats::setNames(grDevices::colorRampPalette(fam[[(i - 1) %% length(fam) + 1]])(max(2, length(s)))[seq_along(s)], s))
    }
    v <- c(v, stats::setNames("grey50", OTHER_GENE))
  }
  c(v, stats::setNames("grey85", NO_MARKER))
}
