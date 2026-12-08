# markers.R - per-genome genotype states for laboratory antibiotics, from published, versioned sources only
# (docs/MARKERS.md). No genotype -> phenotype rule is written here.
#
#   AMRFinderPlus  AMRrules (ESGEM-AMR) genome summary, via amrrules/amrrules_markers.tsv: a call is a marker for
#                  a drug when AMRrules lists it under that CARD drug (or a CARD drug class the antibiotic belongs
#                  to) as 'rule non-S' (an expert rule says I/R), or as 'no rule' when AMRFinderPlus puts it in its
#                  core AMR scope. 'rule S' calls (wild-type, susceptible) are never markers.
#   RGI            CARD's own drug-class annotation of each passing hit (RGI 'Drug Class' = rgi_hits tool_class);
#                  CARD 4.x has no drug-level annotation per model, so RGI markers are class-level.
#   CDC PBP        S. pneumoniae beta-lactams: the CDC predictor's own S/I/R call (spn_pbp/spn_pbp_calls.tsv), one
#                  source per breakpoint context it reports (meningitis, non-meningitis); single-category drugs
#                  are given to both. Marker = predicted I or R. Genomes the predictor could not type are omitted.
# Laboratory antibiotic names are matched to CARD drugs (card_drugs.tsv: exact name, '/' or '_' as '-', CARD
# synonyms, then assets/amrplots/antibiotic_aliases.tsv). An antibiotic matches a marker row whose CARD drug is the
# antibiotic (or, for a mixture without a beta-lactamase inhibitor, one of its components) or whose class-level
# row names a CARD class the antibiotic belongs to (is_a ancestors). Antibiotics with no CARD match get no state.
# Without AMRrules/CARD tables (run_amrrules = false) the older harmonised drug_class matching is used and the
# `basis` column says so.
# Output of genotype_states(): one row per tool x sample x drug: state, marker, basis.

NO_MARKER <- "No marker"
OTHER_GENE <- "Other gene"
PBP_SOURCES <- c("CDC PBP (meningitis)", "CDC PBP (non-meningitis)")
GENERIC_CARD_CLASSES <- c("antibiotic molecule", "process or component of antibiotic biology or chemistry",
                          "antibiotic mixture")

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

# ---- CARD drug vocabulary -------------------------------------------------------------------------------

#' Split a ;-separated cell into a character vector (empty -> character(0))
split_list <- function(x) { x <- x[!is.na(x) & nzchar(x)]; if (!length(x)) character() else trimws(strsplit(x, ";", fixed = TRUE)[[1]]) }

#' Read antibiotic_aliases.tsv (lab_name, card_drug, note); NULL if absent
read_aliases <- function(path) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  readr::read_tsv(path, col_types = readr::cols(.default = "c"), progress = FALSE, comment = "#") %>%
    dplyr::mutate(lab_name = tolower(lab_name), card_drug = tolower(card_drug))
}

#' Resolve laboratory antibiotic names to CARD drug names
#' @param antibiotics lab names (lower case); @param card card_drugs.tsv table; @param aliases read_aliases()
#' @return tibble antibiotic, card_drug (NA if unresolved), how (name / synonym / alias)
resolve_card_drugs <- function(antibiotics, card, aliases = NULL) {
  nm <- tolower(card$drug)
  syn <- tibble::tibble(s = tolower(card$synonyms), d = nm) %>%
    dplyr::mutate(s = strsplit(dplyr::coalesce(s, ""), ";", fixed = TRUE)) %>% tidyr::unnest(s) %>%
    dplyr::filter(nzchar(s)) %>% dplyr::distinct(s, .keep_all = TRUE)
  one <- function(a) {
    cands <- unique(c(a, gsub("[/_]", "-", a), gsub("[/_]", " ", a)))
    for (c in cands) if (c %in% nm) return(c(c, "name"))
    for (c in c(cands, gsub("[-_ /]", "", a))) if (c %in% syn$s) return(c(syn$d[match(c, syn$s)], "synonym"))
    if (!is.null(aliases) && a %in% aliases$lab_name) return(c(aliases$card_drug[match(a, aliases$lab_name)], "alias"))
    c(NA_character_, NA_character_)
  }
  r <- lapply(antibiotics, one)
  tibble::tibble(antibiotic = antibiotics, card_drug = vapply(r, `[`, "", 1), how = vapply(r, `[`, "", 2))
}

#' Marker-row targets of a CARD drug: drugs (itself, or a mixture's components unless one is a beta-lactamase
#' inhibitor) and CARD classes (its class, is_a ancestors, and those of the target drugs; generic terms dropped)
#' @param drug CARD drug name; @param card card_drugs.tsv table
#' @return list(drugs, classes)
card_targets <- function(drug, card) {
  row <- function(d) card[tolower(card$drug) == d, , drop = FALSE]
  r <- row(drug)
  if (!nrow(r)) return(list(drugs = drug, classes = character()))
  comps <- tolower(split_list(r$components[1]))
  anc_of <- function(d) { x <- row(d); if (!nrow(x)) character() else c(x$drug_class[1], split_list(x$ancestors[1])) }
  inhibitor <- any(vapply(comps, function(cn) "beta-lactamase inhibitor" %in% anc_of(cn), logical(1)))
  drugs <- if (length(comps) && !inhibitor) c(drug, comps) else drug
  classes <- setdiff(unique(unlist(lapply(drugs, anc_of))), GENERIC_CARD_CLASSES)
  list(drugs = drugs, classes = classes)
}

#' TRUE for marker rows that apply to a target set
#' @param row_drug CARD drug of each row ("(all)" / "-" = class-level row); @param row_class CARD class of each row
#' @param tg card_targets() result
rows_for_targets <- function(row_drug, row_class, tg) {
  d <- tolower(dplyr::coalesce(row_drug, "-")); cl <- dplyr::coalesce(row_class, "")
  d %in% tg$drugs | (d %in% c("(all)", "-", "") & cl %in% tg$classes)
}

#' Short display name of a marker: the gene, or "<gene> mutation" for point mutations
#' @param x marker labels (AMRrules "gene" / "gene:p.X" / "gene:-", or tool gene names)
marker_display <- function(x) {
  base <- ifelse(grepl(":", x, fixed = TRUE), paste(sub(":.*$", "", x), ifelse(grepl(":-$", x), "inactivated", "mutation")), x)
  shorten(base, 28)
}

# ---- states -----------------------------------------------------------------------------------------------

#' Genotype states from a long marker table (sample, marker, basis) for one tool and drug
#' @param m marker rows already restricted to the drug; @param universe all samples of the tool
#' @param tool tool/source name; @param drug antibiotic; @param top_k markers kept as separate states
#' @return tibble tool, sample, drug, state, marker, basis
states_from_markers <- function(m, universe, tool, drug, top_k = 5) {
  out <- tibble::tibble(tool = tool, sample = universe, drug = drug, state = NO_MARKER, marker = FALSE, basis = NA_character_)
  m <- dplyr::filter(m, sample %in% universe)
  if (!nrow(m)) return(out)
  g <- dplyr::distinct(dplyr::mutate(m, lab = marker_display(marker)), sample, lab, basis)
  top <- utils::head(dplyr::count(dplyr::distinct(g, sample, lab), lab, sort = TRUE)$lab, top_k)
  best <- g %>% dplyr::mutate(r = match(lab, top)) %>% dplyr::group_by(sample) %>%
    dplyr::summarise(state = if (all(is.na(r))) OTHER_GENE else top[min(r, na.rm = TRUE)],
                     basis = paste(sort(unique(basis)), collapse = ";"), .groups = "drop")
  i <- match(out$sample, best$sample); k <- !is.na(i)
  out$state[k] <- best$state[i[k]]; out$basis[k] <- best$basis[i[k]]
  out$marker <- out$state != NO_MARKER
  out
}

#' AMRFinderPlus marker rows from amrrules_markers.tsv: expert-rule non-S, or no rule and AMRFinderPlus core scope
#' @param am amrrules_markers table
amrrules_marker_rows <- function(am) {
  if (!has_rows(am)) return(NULL)
  am %>% dplyr::filter(basis == "rule non-S" | (basis == "no rule" & amrfinder_scope == "core")) %>%
    dplyr::mutate(basis = ifelse(basis == "rule non-S", "AMRrules rule (I/R)", "AMRFinderPlus core, no AMRrules rule"))
}

#' RGI marker rows: one class-level row per passing hit x CARD drug class (RGI 'Drug Class', kept as tool_class).
#' CARD 4.x models carry no drug-level annotation (RGI 6 leaves 'Antibiotic' empty), so CARD's own statement is
#' at class level: a hit is a marker for every antibiotic in that CARD class.
#' @param hits passing RGI hits (tool_class)
rgi_marker_rows <- function(hits) {
  if (!has_rows(hits) || !"tool_class" %in% names(hits)) return(NULL)
  hits %>% dplyr::transmute(sample, marker = gene, drug_class = strsplit(dplyr::coalesce(tool_class, ""), ";", fixed = TRUE)) %>%
    tidyr::unnest(drug_class) %>% dplyr::mutate(drug_class = trimws(drug_class), drug = "-") %>%
    dplyr::filter(nzchar(drug_class)) %>% dplyr::mutate(basis = "CARD drug class (RGI)")
}

#' CDC PBP states (one source per breakpoint context) for the predictor's drugs
#' @param calls spn_pbp_calls table (sample, antibiotic, mic, context, category); @param drugs antibiotics wanted
pbp_states <- function(calls, drugs) {
  if (!has_rows(calls)) return(NULL)
  c <- calls %>% dplyr::filter(antibiotic %in% drugs, category %in% c("S", "I", "R"))
  if (!nrow(c)) return(NULL)
  ctx <- c(meningitis = PBP_SOURCES[1], `non-meningitis` = PBP_SOURCES[2])
  dplyr::bind_rows(
    dplyr::filter(c, context %in% names(ctx)) %>% dplyr::mutate(tool = ctx[context]),
    dplyr::filter(c, context == "single") %>% dplyr::select(-context) %>% tidyr::crossing(tool = PBP_SOURCES)) %>%
    dplyr::transmute(tool, sample, drug = antibiotic, state = paste0("Predicted ", category),
                     marker = category %in% c("I", "R"), basis = "CDC PBP predictor (spn-pbp-amr)")
}

#' TRUE for hits whose ;-separated drug_class shares a class with `classes` (fallback without AMRrules/CARD)
class_match <- function(drug_class, classes) {
  purrr::map_lgl(strsplit(tidyr::replace_na(drug_class, ""), ";", fixed = TRUE), ~ any(.x %in% classes))
}

#' Fallback states from the harmonised drug_class of the passing hits (no AMRrules / CARD tables available)
states_from_drug_class <- function(hits, universe, ab, tool, drugs, top_k = 5) {
  purrr::map_dfr(drugs, function(d) {
    cls <- strsplit(ab$drug_class[match(d, ab$antibiotic)] %||% "", ";", fixed = TRUE)[[1]]
    h <- hits[class_match(hits$drug_class, cls), , drop = FALSE]
    m <- tibble::tibble(sample = h$sample, marker = ifelse(h$mechanism %in% c("point", "rrna"), paste0(sub("_.*$", "", h$gene), ":p"), h$gene),
                        basis = "harmonised drug class (fallback)")
    states_from_markers(m, universe, tool, d, top_k)
  })
}

#' Genotype states for every source x genome x drug
#' @param d load_outdir() result; @param drugs antibiotics (lower case); @param ab read_antibiotics() table
#' @param aliases read_aliases() table; @param top_k markers kept as separate states
#' @return tibble tool, sample, drug, state, marker, basis (attribute "drug_map": antibiotic -> CARD drug)
genotype_states <- function(d, drugs, ab, aliases = NULL, top_k = 5) {
  card <- d$card_drugs
  dm <- if (has_rows(card)) resolve_card_drugs(drugs, card, aliases) else NULL
  out <- list()
  for (tool in intersect(TOOLS, names(d$hits))) {
    uni <- tool_universe(d, tool)
    rows <- if (tool == "AMRFinderPlus") amrrules_marker_rows(d$amrrules_markers) else rgi_marker_rows(d$hits[[tool]])
    if (is.null(rows) || is.null(dm)) {
      out[[tool]] <- states_from_drug_class(d$hits[[tool]], uni, ab, tool, drugs, top_k)
      next
    }
    out[[tool]] <- purrr::map_dfr(drugs, function(a) {
      cd <- dm$card_drug[match(a, dm$antibiotic)]
      if (is.na(cd)) return(NULL)
      tg <- card_targets(cd, card)
      states_from_markers(rows[rows_for_targets(rows$drug, rows$drug_class, tg), , drop = FALSE], uni, tool, a, top_k)
    })
  }
  out$pbp <- pbp_states(d$spn_pbp_calls, drugs)
  res <- dplyr::bind_rows(out)
  attr(res, "drug_map") <- dm
  res
}

#' Antibiotics to compare with laboratory phenotypes: >= `min_res` lab-resistant isolates, most-resistant first
#' (at most `max_drugs`); with a CARD table only antibiotics that resolve to a CARD drug or have CDC PBP calls
#' @param pheno read_phenotypes(); @param ab antibiotics table; @param card card_drugs table or NULL
#' @param aliases read_aliases(); @param pbp_drugs antibiotics with CDC PBP calls
choose_drugs <- function(pheno, ab, card = NULL, aliases = NULL, pbp_drugs = character(), min_res = 5, max_drugs = 8) {
  if (!has_rows(pheno)) return(character())
  cand <- pheno %>% dplyr::filter(phenotype == "Resistant") %>% dplyr::count(antibiotic, sort = TRUE) %>%
    dplyr::filter(n >= min_res) %>% dplyr::pull(antibiotic)
  ok <- if (has_rows(card)) {
    dm <- resolve_card_drugs(cand, card, aliases)
    cand[!is.na(dm$card_drug) | cand %in% pbp_drugs]
  } else cand[cand %in% ab$antibiotic]
  utils::head(ok, max_drugs)
}

#' Colour per genotype state: a sequential hue family per drug (darker = more prevalent); predicted categories
#' R/I/S fixed; "Other gene" grey50; "No marker" grey85
#' @param states genotype_states() result
#' @return named character vector (names = states, in legend order)
state_colours <- function(states) {
  fixed <- c(`Predicted R` = "#67000d", `Predicted I` = "#ef6548", `Predicted S` = "#fdd0a2")
  fam <- list(c("#08306b", "#c6dbef"), c("#7f2704", "#fdd0a2"), c("#3f007d", "#dadaeb"), c("#00441b", "#c7e9c0"),
              c("#67000d", "#fcbba1"), c("#014636", "#d0f0ea"), c("#49006a", "#fcc5c0"), c("#252525", "#d9d9d9"))
  v <- character()
  drugs <- unique(states$drug)
  for (i in seq_along(drugs)) {
    s <- states %>% dplyr::filter(drug == drugs[i], !state %in% c(NO_MARKER, OTHER_GENE, names(fixed)), !state %in% names(v)) %>%
      dplyr::count(state, sort = TRUE) %>% dplyr::pull(state)
    if (length(s)) v <- c(v, stats::setNames(grDevices::colorRampPalette(fam[[(i - 1) %% length(fam) + 1]])(max(2, length(s)))[seq_along(s)], s))
  }
  c(v, fixed[names(fixed) %in% states$state], stats::setNames("grey50", OTHER_GENE), stats::setNames("grey85", NO_MARKER))
}
