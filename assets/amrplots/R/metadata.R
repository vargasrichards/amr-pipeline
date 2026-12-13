# metadata.R - metadata cleaners and derived fields (species-agnostic).

MISSING_VALUES <- c("", "not applicable", "missing", "not collected", "not known", "unknown", "NA",
                    "not provided", "-", "none")

#' Replace placeholder strings ("missing", "not applicable", ...) with NA
#' @param x character vector
clean_missing <- function(x) ifelse(is.na(x) | tolower(x) %in% tolower(MISSING_VALUES), NA_character_, x)

#' Optional cleaner: recode BV-BRC isolation_country "Georgia" that refers to the US state
#'
#' BV-BRC lists some genomes (e.g. 90 S. pneumoniae genomes of BioProject PRJEB3084) as "Georgia" although
#' their BioSample geo_loc_name says USA. A record is recoded when country == "Georgia" and either the
#' BioProject is in `bioprojects` or geo_loc_name starts with USA/UNITED STATES.
#' @param md metadata with column country (and optionally bvbrc_bioproject_accession, bs_geo_loc_name)
#' @param bioprojects BioProjects whose "Georgia" means the US state
#' @param quiet suppress the count message
#' @return md with recoded country
recode_us_georgia <- function(md, bioprojects = "PRJEB3084", quiet = FALSE) {
  bp <- if ("bvbrc_bioproject_accession" %in% names(md)) md$bvbrc_bioproject_accession else NA
  geo <- if ("bs_geo_loc_name" %in% names(md)) md$bs_geo_loc_name else NA
  hit <- md$country %in% "Georgia" &
    (bp %in% bioprojects | stringr::str_detect(tidyr::replace_na(geo, ""), stringr::regex("^(USA|UNITED STATES)", TRUE)))
  if (!quiet) message("recoded Georgia (US state) -> USA: ", sum(hit))
  md$country[hit] <- "USA"
  md
}

#' Classify free-text isolation source into Invasive / Carriage / Other / NA
#' Invasive: blood, CSF, meningitis, pleural, bacteraemia; Carriage: nasopharyngeal, nasal, throat, carriage.
#' @param x character vector
classify_site <- function(x) {
  s <- stringr::str_to_lower(tidyr::replace_na(x, ""))
  dplyr::case_when(
    stringr::str_detect(s, "blood|csf|cerebrospinal|invasive|meningitis|pleural|bacter") ~ "Invasive",
    stringr::str_detect(s, "naso|nasal|carriage|throat") ~ "Carriage",
    s == "" | stringr::str_detect(s, "missing|not |unknown|lab") ~ NA_character_,
    TRUE ~ "Other")
}

#' Add fixed-width collection-year bins
#' @param df tibble with numeric `year`
#' @param width bin width in years (bins start at multiples of `width`)
#' @param min_year drop records collected before this year (also drops NA years)
#' @return df with bin (start year), mid (bin midpoint) and bin_lab ("2005-09", or "2005" for width 1)
add_year_bins <- function(df, width = 5, min_year = 1990) {
  df %>% dplyr::filter(!is.na(year), year >= min_year) %>%
    dplyr::mutate(bin = width * floor(year / width), mid = bin + (width - 1) / 2,
                  bin_lab = if (width == 1) as.character(bin) else sprintf("%d-%02d", bin, (bin + width - 1) %% 100))
}

#' Species key as in the CONTRACT: every non-alphanumeric run replaced by "_"
#' @param species species name, e.g. "Streptococcus pneumoniae"
species_key <- function(species) gsub("[^A-Za-z0-9]+", "_", trimws(species))
