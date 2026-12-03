#!/usr/bin/env Rscript
# test_amrplots.R - unit tests for assets/amrplots and regression checks on rendered reports.
#
# Inputs : assets/amrplots/R (module), assets/marker_sets/Streptococcus_pneumoniae.tsv, and optionally the reports
#          written by tests/plotting/run_tests.sh under --reports (spn_report, kpn_report, empty_report).
# Outputs: one line per check ("ok"/"FAIL") and exit status 1 if any check fails.
# Usage  : Rscript tests/plotting/test_amrplots.R [--repo DIR] [--reports DIR]
args <- commandArgs(trailingOnly = TRUE)
if (any(args %in% c("-h", "--help"))) { cat("Usage: test_amrplots.R [--repo DIR] [--reports DIR]\n"); quit(status = 0) }
opt <- function(k, d) { i <- match(paste0("--", k), args); if (is.na(i)) d else args[i + 1] }
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
REPO <- normalizePath(opt("repo", file.path(dirname(normalizePath(self)), "..", "..")))
REPORTS <- opt("reports", file.path(REPO, "tests", "plotting", "out"))
options(amrplots.dir = file.path(REPO, "assets", "amrplots", "R"))
suppressMessages(source(file.path(getOption("amrplots.dir"), "load.R")))

N_FAIL <- 0
#' Record one check
check <- function(name, ok) {
  ok <- isTRUE(ok)
  cat(sprintf("%-4s %s\n", if (ok) "ok" else "FAIL", name))
  if (!ok) N_FAIL <<- N_FAIL + 1
}
near <- function(a, b, tol = 0.01) isTRUE(all(abs(a - b) < tol))

# ---- stats ----------------------------------------------------------------------------------
w <- wilson_ci(c(5, 0), c(10, 10))
check("wilson_ci 5/10 = 50 [23.66, 76.34]", near(unlist(w[1, ]), c(50, 23.66, 76.34)))
check("wilson_ci 0/10 = 0 [0, 27.75]", near(unlist(w[2, ]), c(0, 0, 27.75)))
check("wilson_ci n = 0 gives NA", is.na(wilson_ci(0, 0)$pct))
check("cohen_kappa perfect agreement = 1", near(cohen_kappa(10, 0, 0, 90), 1))
check("cohen_kappa chance agreement = 0", near(cohen_kappa(25, 25, 25, 25), 0))

# ---- marker rules ---------------------------------------------------------------------------
r <- parse_rule("2/3: ^pbp1a & ^pbp2b & ^pbp2x")
check("parse_rule k/N prefix", r$k == 2 && length(r$terms) == 3)
check("parse_rule single term", parse_rule("^erm")$k == 1)
genes <- tibble::tribble(~sample, ~gene,
  "g1", "pbp1a_T371S", "g1", "pbp2b_E476G", "g1", "pbp2x_T338A",
  "g2", "pbp2b_E476G", "g2", "pbp2x_L546V", "g2", "erm(B)", "g2", "mef(A)",
  "g3", "pbp2x_T338A", "g3", "erm(B)",
  "g4", "blaTEM-1", "g4", "tet(M)", "g4", "tet(O)")
check("samples_matching all terms", identical(sort(samples_matching(genes, "^pbp1a & ^pbp2b & ^pbp2x")), "g1"))
check("samples_matching 2/3", identical(sort(samples_matching(genes, "2/3: ^pbp1a & ^pbp2b & ^pbp2x")), c("g1", "g2")))
ms <- read_marker_set(file.path(REPO, "assets", "marker_sets"), "Streptococcus pneumoniae")
check("pneumococcal marker set loads", has_rows(ms) && all(c("penicillin", "erythromycin") %in% ms$drug))
st <- states_from_marker_set(genes, c("g1", "g2", "g3", "g4", "g5"), ms, "AMRFinderPlus",
                             c("penicillin", "erythromycin", "tetracycline"))
s_of <- function(s, d) st$state[st$sample == s & st$drug == d]
check("PBP count states", s_of("g1", "penicillin") == "pbp1a + pbp2b + pbp2x" && s_of("g2", "penicillin") == "Two altered PBPs" &&
        s_of("g3", "penicillin") == "One altered PBP")
check("beta-lactamase state is not a marker", s_of("g4", "penicillin") == "Beta-lactamase" &&
        !st$marker[st$sample == "g4" & st$drug == "penicillin"])
check("erm + mef state", s_of("g2", "erythromycin") == "erm + mef" && s_of("g3", "erythromycin") == "erm")
check("tet(M) + other tet state", s_of("g4", "tetracycline") == "tet(M) + other tet")
check("genome without hits = No marker", all(st$state[st$sample == "g5"] == NO_MARKER))
st_r <- states_from_marker_set(tibble::tibble(sample = "x", gene = "ErmB"), "x", ms, "RGI", "erythromycin")
check("RGI tool-specific regex (ErmB)", st_r$state == "erm")
bad <- tempfile(); dir.create(bad)
readr::write_tsv(tibble::tibble(drug = "x", tool = "any", state = "No marker", gene_regex = "a", priority = 1, colour = "red"),
                 file.path(bad, "Foo_bar.tsv"))
check("marker set listing 'No marker' is rejected", inherits(try(read_marker_set(bad, "Foo bar"), silent = TRUE), "try-error"))
check("missing marker set -> NULL", is.null(suppressMessages(read_marker_set(bad, "Escherichia coli"))))

# ---- drug_class defaults ---------------------------------------------------------------------
ab <- read_antibiotics(file.path(REPO, "assets", "amrplots", "antibiotics.tsv"))
hits <- tibble::tribble(~sample, ~gene, ~drug_class, ~mechanism,
  "a", "blaKPC-2", "beta-lactam;carbapenem", "gene", "a", "blaTEM-1", "beta-lactam", "gene",
  "b", "blaTEM-1", "beta-lactam", "gene", "c", "gyrA_S83L", "quinolone", "point")
dd <- states_from_drug_class(hits, c("a", "b", "c", "d"), ab, "AMRFinderPlus", c("meropenem", "ampicillin", "ciprofloxacin"))
d_of <- function(s, d) dd$state[dd$sample == s & dd$drug == d]
check("carbapenem class needed for meropenem", d_of("a", "meropenem") == "blaKPC-2" && d_of("b", "meropenem") == NO_MARKER)
check("beta-lactam genes count for ampicillin", d_of("b", "ampicillin") == "blaTEM-1")
check("point mutation label", d_of("c", "ciprofloxacin") == "gyrA mutation")
check("co-trimoxazole maps to two classes", ab$drug_class[ab$antibiotic == "trimethoprim/sulfamethoxazole"] == "trimethoprim;sulfonamide")
cols <- state_colours(dd)
check("state_colours covers all states", all(unique(dd$state) %in% names(cols)) && cols[[NO_MARKER]] == "grey85")

# ---- class counting and concordance ----------------------------------------------------------
cp <- tibble::tibble(sample = c("s1", "s2"), macrolide = 1:0, lincosamide = 1:0, streptogramin = 1:0,
                     `beta-lactam` = c(1L, 1L), carbapenem = c(1L, 0L), tetracycline = c(1L, 0L), other = c(1L, 1L))
cc <- count_classes(cp)
check("count_classes merges MLS and beta-lactam subclasses, drops other", identical(cc$n_classes, c(3L, 1L)) && identical(cc$multidrug, c(TRUE, FALSE)))
conc <- concordance_counts(tibble::tibble(sample = c("a", "b", "c"), x = c(1L, 1L, 0L)),
                           tibble::tibble(sample = c("a", "b", "c"), x = c(1L, 0L, 0L), y = c(0L, 0L, 1L)), "drug_class")
check("concordance_counts 2x2 with feature missing in one tool",
      conc$n_both[conc$drug_class == "x"] == 1 && conc$n_rgi_only[conc$drug_class == "x"] == 1 &&
        conc$n_amrfinder_only[conc$drug_class == "y"] == 1)

# ---- io ---------------------------------------------------------------------------------------
flat <- tempfile(); dir.create(flat)
writeLines("sample\tantibiotic\tphenotype\tn_records\nS1\tPenicillin\tResistant\t1\nS1\tErythromycin\tconflict\t2", file.path(flat, "phenotypes_collapsed.tsv"))
p <- locate_tables(flat)
check("locate_tables finds flat staged files", !is.na(p$phenotypes) && is.na(p$rgi_hits))
ph <- read_phenotypes(p$phenotypes)
check("read_phenotypes lower-cases antibiotics and drops conflicts", nrow(ph) == 1 && ph$antibiotic == "penicillin")
check("figure functions skip on NULL input", is.null(suppressMessages(plot_qc_overview(NULL, NULL))) &&
        is.null(suppressMessages(plot_mge_overview(NULL, NULL, NULL))) && is.null(suppressMessages(plot_concordance(NULL, NULL))))

# ---- rendered reports ------------------------------------------------------------------------
idx <- function(r) { f <- file.path(REPORTS, r, "report_index.md"); if (file.exists(f)) readLines(f) else NULL }
spn <- file.path(REPORTS, "spn_report")
if (dir.exists(spn)) {
  s <- readr::read_tsv(file.path(spn, "tables", "resistant_marker_summary.tsv"), show_col_types = FALSE)
  expected <- tibble::tribble(~drug, ~RGI, ~AMRFinderPlus,
    "penicillin", 0, 98.1, "erythromycin", 70.5, 97.0, "tetracycline", 95.2, 95.2,
    "clindamycin", 99.1, 99.1, "chloramphenicol", 61.6, 61.6, "trimethoprim/sulfamethoxazole", 0, 0)
  got <- s %>% dplyr::mutate(pct = round(pct, 1)) %>% dplyr::select(drug, tool, pct) %>%
    tidyr::pivot_wider(names_from = tool, values_from = pct)
  cmp <- dplyr::inner_join(expected, got, by = "drug", suffix = c("_exp", "_got"))
  for (i in seq_len(nrow(cmp)))
    check(sprintf("spn %% lab-resistant with marker, %s: RGI %.1f / AMRFinderPlus %.1f", cmp$drug[i], cmp$RGI_got[i], cmp$AMRFinderPlus_got[i]),
          near(cmp$RGI_got[i], cmp$RGI_exp[i], 0.05) && near(cmp$AMRFinderPlus_got[i], cmp$AMRFinderPlus_exp[i], 0.05))
  check("spn: all 6 verified antibiotics present", nrow(cmp) == 6)
  want <- c("qc_overview", "amr_classes", "amr_genes", "concordance", "map_overview", "map_classes_RGI",
            "map_classes_AMRFinderPlus", "map_phenotype", "trend_by_country", "resistant_states")
  check("spn: expected figures written (PNG + PDF)", all(file.exists(file.path(spn, "figures", paste0(rep(want, each = 2), c(".png", ".pdf"))))))
  check("spn: MGE figures skipped (no geNomad input)", any(grepl("^\\| mge_overview \\| skipped", idx("spn_report"))))
}
kpn <- file.path(REPORTS, "kpn_report")
if (dir.exists(kpn)) {
  check("kpn: MGE figures written", all(file.exists(file.path(kpn, "figures", c("mge_overview.png", "mge_replicons.png")))))
  check("kpn: concordance skipped (one tool)", any(grepl("^\\| concordance \\| skipped", idx("kpn_report"))))
  loc <- readr::read_tsv(file.path(REPO, "tests", "plotting", "fixtures", "kpn", "mge_amr", "amr_locations.tsv"), show_col_types = FALSE)
  check("kpn: blaKPC-14 located on a plasmid", loc$location[loc$gene == "blaKPC-14"] == "plasmid")
}
emp <- file.path(REPORTS, "empty_report")
if (dir.exists(emp)) check("empty input: index written, no figures", file.exists(file.path(emp, "report_index.md")) &&
                             !length(list.files(file.path(emp, "figures"))))

cat(sprintf("\n%d check(s) failed\n", N_FAIL))
quit(status = as.integer(N_FAIL > 0), save = "no")
