# stats.R - proportions with binomial uncertainty and two-rater agreement.

#' Wilson score interval for a binomial proportion
#' @param k successes; @param n trials (vectorised); @param conf confidence level
#' @return tibble pct, lo, hi (percent; NA where n == 0)
wilson_ci <- function(k, n, conf = 0.95) {
  z <- stats::qnorm(1 - (1 - conf) / 2)
  n0 <- ifelse(n > 0, n, NA_real_)
  p <- k / n0; d <- 1 + z^2 / n0
  ctr <- (p + z^2 / (2 * n0)) / d
  h <- z * sqrt(p * (1 - p) / n0 + z^2 / (4 * n0^2)) / d
  tibble::tibble(pct = 100 * p, lo = 100 * pmax(0, ctr - h), hi = 100 * pmin(1, ctr + h))
}

#' Proportion of TRUE in `flag` by groups, with Wilson interval and a minimum-n filter
#' @param df tibble; @param flag unquoted logical column; @param ... grouping columns
#' @param min_n groups with fewer rows are dropped
#' @return tibble: grouping columns, k, n, pct, lo, hi
prevalence_by <- function(df, flag, ..., min_n = 1) {
  out <- df %>% dplyr::group_by(...) %>%
    dplyr::summarise(k = sum({{ flag }}), n = dplyr::n(), .groups = "drop") %>%
    dplyr::filter(n >= min_n)
  dplyr::bind_cols(out, wilson_ci(out$k, out$n))
}

#' Cohen's kappa for two binary raters from 2x2 counts
#' @param both,a_only,b_only,neither counts (vectorised)
#' @return numeric kappa (NA when expected agreement is 1)
cohen_kappa <- function(both, a_only, b_only, neither) {
  n <- both + a_only + b_only + neither
  po <- (both + neither) / n
  pa <- (both + a_only) / n; pb <- (both + b_only) / n
  pe <- pa * pb + (1 - pa) * (1 - pb)
  ifelse(abs(1 - pe) < 1e-12, NA_real_, (po - pe) / (1 - pe))
}
