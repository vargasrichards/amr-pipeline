# performance.R - genotype vs laboratory phenotype: categorical performance and CDC PBP MIC agreement.
#
# Categorical: per source x antibiotic, genomes with a lab call 'Resistant' (positive) or 'Susceptible'
# (negative) from metadata/phenotypes_collapsed.tsv; 'Intermediate' / 'Nonsusceptible' calls are counted
# (n_lab_other) but not reclassified. Marker = genotype_states()$marker. Sensitivity = TP / (TP + FN),
# specificity = TN / (TN + FP), PPV, NPV, each with a Wilson 95% interval.
# MIC: CDC PBP predicted MIC vs laboratory MIC (metadata/bvbrc_amr_phenotypes.tsv measurement_sign/value) for the
# same genome and antibiotic. Each MIC is an interval of doubling dilutions (round(log2 MIC); '<=' open below,
# '>=' open above, '<' / '>' one dilution beyond). Essential agreement (EA) = the two intervals are within one
# doubling dilution (the metric of Li et al. 2016/2017). Genomes with conflicting lab MICs are excluded.

#' Categorical performance of every genotype source against laboratory R/S
#' @param states genotype_states() output; @param pheno read_phenotypes() output
#' @return tibble source, drug, n, TP, FN, FP, TN, n_lab_other, sensitivity/specificity/ppv/npv (+ _lo, _hi)
genotype_lab_performance <- function(states, pheno) {
  if (!has_rows(states) || !has_rows(pheno)) return(NULL)
  lab <- pheno %>% dplyr::filter(antibiotic %in% unique(states$drug)) %>%
    dplyr::transmute(sample, drug = antibiotic, lab = phenotype)
  j <- dplyr::inner_join(states, lab, by = c("sample", "drug"), relationship = "many-to-many")
  if (!nrow(j)) return(NULL)
  out <- j %>% dplyr::group_by(source = tool, drug) %>% dplyr::summarise(
    TP = sum(marker & lab == "Resistant"), FN = sum(!marker & lab == "Resistant"),
    FP = sum(marker & lab == "Susceptible"), TN = sum(!marker & lab == "Susceptible"),
    n_lab_other = sum(!lab %in% c("Resistant", "Susceptible")), .groups = "drop") %>%
    dplyr::mutate(n = TP + FN + FP + TN)
  add <- function(df, nm, k, n) { ci <- wilson_ci(k, n); df[[nm]] <- ci$pct; df[[paste0(nm, "_lo")]] <- ci$lo; df[[paste0(nm, "_hi")]] <- ci$hi; df }
  out <- add(out, "sensitivity", out$TP, out$TP + out$FN)
  out <- add(out, "specificity", out$TN, out$TN + out$FP)
  out <- add(out, "ppv", out$TP, out$TP + out$FP)
  out <- add(out, "npv", out$TN, out$TN + out$FN)
  dplyr::relocate(out, source, drug, n)
}

#' Dot-and-interval plot of sensitivity and specificity per antibiotic and source
#' @param perf genotype_lab_performance() output; @param ab antibiotics table; @param min_n minimum R or S genomes
genotype_performance_plot <- function(perf, ab, min_n = 10) {
  fig <- "genotype_performance"
  if (!has_rows(perf)) return(skip_figure(fig, "no genome with both a genotype state and a laboratory R/S call"))
  d <- dplyr::bind_rows(
    perf %>% dplyr::filter(TP + FN >= min_n) %>% dplyr::transmute(source, drug, metric = "Sensitivity", pct = sensitivity, lo = sensitivity_lo, hi = sensitivity_hi),
    perf %>% dplyr::filter(TN + FP >= min_n) %>% dplyr::transmute(source, drug, metric = "Specificity", pct = specificity, lo = specificity_lo, hi = specificity_hi))
  if (!nrow(d)) return(skip_figure(fig, sprintf("no antibiotic with >= %d lab-resistant or susceptible genomes", min_n)))
  lv <- intersect(names(SOURCE_COLOURS), unique(d$source))
  d <- dplyr::mutate(d, drug = factor(drug_labels(drug, ab), rev(sort(unique(drug_labels(drug, ab))))),
                     source = factor(source, lv))
  ggplot2::ggplot(d, ggplot2::aes(pct, drug, colour = source)) +
    ggplot2::geom_pointrange(ggplot2::aes(xmin = lo, xmax = hi), size = 0.18, linewidth = 0.35,
                             position = ggplot2::position_dodge(width = 0.7)) +
    ggplot2::facet_wrap(~metric, nrow = 1) +
    ggplot2::scale_colour_manual(values = SOURCE_COLOURS, breaks = lv, name = NULL) +
    ggplot2::scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
    ggplot2::labs(x = "%", y = NULL) +
    theme_amr() + ggplot2::theme(legend.position = "top", legend.justification = "left")
}

#' Parse MIC strings / sign + value into doubling-dilution intervals
#' @param sign "<=", "<", "=", ">=", ">" or "" (treated as "="); @param value numeric MIC (mg/L)
#' @return tibble lo, hi (integer log2 dilutions; -Inf / Inf when open)
mic_interval <- function(sign, value) {
  v <- round(log2(suppressWarnings(as.numeric(value))))
  s <- dplyr::coalesce(trimws(sign), "")
  tibble::tibble(lo = dplyr::case_when(s %in% c("<=", "<") ~ -Inf, s == ">" ~ v + 1, TRUE ~ v),
                 hi = dplyr::case_when(s %in% c(">=", ">") ~ Inf, s == "<" ~ v - 1, TRUE ~ v))
}

#' Split a predicted MIC string ("<= 0.03", "= 0.25", "> 4") into sign and value
split_mic <- function(x) {
  m <- stringr::str_match(trimws(x), "^(<=|>=|<|>|=)?\\s*([0-9]*\\.?[0-9]+)$")
  tibble::tibble(sign = dplyr::coalesce(m[, 2], "="), value = suppressWarnings(as.numeric(m[, 3])))
}

#' Display label of an MIC interval bound ("<=0.03", "0.25", ">=8")
mic_label <- function(sign, value) {
  s <- dplyr::recode(dplyr::coalesce(sign, "="), `=` = "", `<=` = "\u2264", `>=` = "\u2265", .default = sign)
  paste0(s, format(value, drop0trailing = TRUE, trim = TRUE))
}

#' Pair CDC PBP predicted MICs with laboratory MICs
#' @param pred spn_pbp_calls table; @param ast BV-BRC record table (bvbrc_amr_phenotypes.tsv)
#' @return tibble sample, drug, pred_*, lab_*, dist (doubling dilutions between intervals), ea (logical)
pbp_mic_pairs <- function(pred, ast) {
  if (!has_rows(pred) || !has_rows(ast) || !all(c("measurement_value", "antibiotic") %in% names(ast))) return(NULL)
  sid <- if ("requested" %in% names(ast)) "requested" else "sample"
  p <- pred %>% dplyr::distinct(sample, drug = antibiotic, mic) %>% dplyr::bind_cols(split_mic(.$mic)) %>%
    dplyr::filter(!is.na(value)) %>% dplyr::rename(pred_sign = sign, pred_value = value)
  l <- ast %>% dplyr::transmute(sample = .data[[sid]], drug = tolower(trimws(antibiotic)),
                                lab_sign = dplyr::coalesce(measurement_sign, ""),
                                lab_value = suppressWarnings(as.numeric(measurement_value))) %>%
    dplyr::filter(!is.na(lab_value), drug %in% unique(p$drug)) %>% dplyr::distinct() %>%
    dplyr::group_by(sample, drug) %>% dplyr::filter(dplyr::n() == 1) %>% dplyr::ungroup()   # conflicting lab MICs dropped
  j <- dplyr::inner_join(p, l, by = c("sample", "drug"))
  if (!nrow(j)) return(NULL)
  a <- mic_interval(j$pred_sign, j$pred_value); b <- mic_interval(j$lab_sign, j$lab_value)
  j$dist <- pmax(0, pmax(a$lo, b$lo) - pmin(a$hi, b$hi))
  j$ea <- j$dist <= 1
  j
}

#' Essential agreement per antibiotic (Wilson 95%)
#' @param pairs pbp_mic_pairs() output
pbp_mic_agreement <- function(pairs) {
  if (!has_rows(pairs)) return(NULL)
  prevalence_by(pairs, ea, drug) %>% dplyr::rename(n_pairs = n, n_ea = k, ea_pct = pct, ea_lo = lo, ea_hi = hi)
}

#' Predicted vs laboratory MIC counts (tiles), one panel per antibiotic
#' @param pairs pbp_mic_pairs() output; @param ab antibiotics table
pbp_mic_plot <- function(pairs, ab) {
  fig <- "pbp_mic_agreement"
  if (!has_rows(pairs)) return(skip_figure(fig, "no genome with both a CDC PBP predicted MIC and a laboratory MIC"))
  lv <- function(sign, value) {
    k <- dplyr::distinct(tibble::tibble(sign, value, key = round(log2(value)) + dplyr::case_when(sign %in% c("<=", "<") ~ -0.1, sign %in% c(">=", ">") ~ 0.1, TRUE ~ 0)))
    k <- dplyr::arrange(k, key); unique(mic_label(k$sign, k$value))
  }
  d <- pairs %>% dplyr::mutate(pred = mic_label(pred_sign, pred_value), lab = mic_label(lab_sign, lab_value)) %>%
    dplyr::count(drug, pred, lab, ea) %>%
    dplyr::mutate(pred = factor(pred, lv(pairs$pred_sign, pairs$pred_value)), lab = factor(lab, lv(pairs$lab_sign, pairs$lab_value)),
                  drug = drug_labels(drug, ab), ea = factor(ifelse(ea, "Within 1 dilution", "Outside"), c("Within 1 dilution", "Outside")))
  ggplot2::ggplot(d, ggplot2::aes(pred, lab)) +
    ggplot2::geom_tile(ggplot2::aes(fill = ea), colour = "white", linewidth = 0.3) +
    ggplot2::geom_text(ggplot2::aes(label = n), size = 1.7, colour = "black") +
    ggplot2::facet_wrap(~drug, scales = "free") +
    ggplot2::scale_fill_manual(values = c(`Within 1 dilution` = "#c6dbef", Outside = "#fcbba1"), name = NULL, drop = FALSE) +
    ggplot2::labs(x = "Predicted MIC (mg/L)", y = "Laboratory MIC (mg/L)") +
    theme_amr() + ggplot2::theme(legend.position = "top", legend.justification = "left",
                                 axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1))
}
