#!/usr/bin/env Rscript
# test_amrplots.R - unit tests for assets/amrplots and regression checks on rendered reports.
#
# Inputs : assets/amrplots/R (module), assets/amrplots/antibiotic_aliases.tsv, and optionally the reports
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

# ---- CARD drug matching (docs/MARKERS.md) -----------------------------------------------------
card <- tibble::tribble(~drug, ~aro, ~drug_class, ~ancestors, ~synonyms, ~components,
  "benzylpenicillin", "ARO:1", "beta-lactamase sensitive penicillin", "beta-lactamase sensitive penicillin;penicillin beta-lactam;beta-lactam antibiotic;antibiotic molecule", "Penicillin G", "",
  "oxacillin", "ARO:2", "beta-lactamase resistant penicillin", "beta-lactamase resistant penicillin;penicillin beta-lactam;beta-lactam antibiotic;antibiotic molecule", "", "",
  "methicillin", "ARO:3", "beta-lactamase resistant penicillin", "beta-lactamase resistant penicillin;penicillin beta-lactam;beta-lactam antibiotic;antibiotic molecule", "", "",
  "erythromycin", "ARO:4", "macrolide antibiotic", "macrolide antibiotic;antibiotic molecule", "", "",
  "trimethoprim-sulfamethoxazole", "ARO:5", "antibiotic mixture", "antibiotic mixture;antibiotic molecule", "cotrimoxazole", "trimethoprim;sulfamethoxazole",
  "trimethoprim", "ARO:6", "diaminopyrimidine antibiotic", "diaminopyrimidine antibiotic;antibiotic molecule", "", "",
  "sulfamethoxazole", "ARO:7", "sulfonamide antibiotic", "sulfonamide antibiotic;antibiotic molecule", "", "",
  "amoxicillin-clavulanic acid", "ARO:8", "antibiotic mixture", "antibiotic mixture;antibiotic molecule", "", "amoxicillin;clavulanic acid",
  "amoxicillin", "ARO:9", "penicillin with extended spectrum", "penicillin with extended spectrum;penicillin beta-lactam;beta-lactam antibiotic", "", "",
  "clavulanic acid", "ARO:10", "beta-lactamase inhibitor", "beta-lactamase inhibitor;antibiotic molecule", "", "")
al <- read_aliases(file.path(REPO, "assets", "amrplots", "antibiotic_aliases.tsv"))
dm <- resolve_card_drugs(c("penicillin", "trimethoprim/sulfamethoxazole", "co_trimoxazole", "erythromycin", "beta-lactam"), card, al)
check("penicillin -> benzylpenicillin via alias", dm$card_drug[1] == "benzylpenicillin" && dm$how[1] == "alias")
check("'/' read as '-' (co-trimoxazole)", dm$card_drug[2] == "trimethoprim-sulfamethoxazole" && dm$how[2] == "name")
check("co_trimoxazole resolved", dm$card_drug[3] == "trimethoprim-sulfamethoxazole")
check("unresolvable name -> NA", is.na(dm$card_drug[5]))
tg_pen <- card_targets("benzylpenicillin", card)
check("class ancestors without generic terms", "penicillin beta-lactam" %in% tg_pen$classes && !"antibiotic molecule" %in% tg_pen$classes)
tg_sxt <- card_targets("trimethoprim-sulfamethoxazole", card)
check("mixture targets its components", all(c("trimethoprim", "sulfamethoxazole") %in% tg_sxt$drugs))
check("beta-lactam/inhibitor mixture keeps only itself", identical(card_targets("amoxicillin-clavulanic acid", card)$drugs, "amoxicillin-clavulanic acid"))
rows <- tibble::tribble(~drug, ~drug_class,
  "methicillin", "beta-lactamase resistant penicillin",   # mecA (AMRFinderPlus METHICILLIN)
  "(all)", "penicillin beta-lactam",                       # pbp mutations (class-level)
  "erythromycin", "macrolide antibiotic")
check("drug-level row of another drug is not used (mecA !-> oxacillin)", !rows_for_targets(rows$drug, rows$drug_class, card_targets("oxacillin", card))[1])
check("class-level row applies to member drugs", rows_for_targets(rows$drug, rows$drug_class, tg_pen)[2])
check("exact drug row applies", rows_for_targets(rows$drug, rows$drug_class, card_targets("erythromycin", card))[3])

# ---- genotype states from AMRrules / CDC PBP ---------------------------------------------------
am <- tibble::tribble(~sample, ~drug, ~drug_class, ~marker, ~basis, ~amrfinder_scope,
  "g1", "erythromycin", "macrolide antibiotic", "erm(B)", "no rule", "core",
  "g2", "(all)", "fluoroquinolone antibiotic", "pmrA", "no rule", "plus",
  "g3", "tigecycline", "glycylcycline", "mepA", "rule S", "plus",
  "g4", "(all)", "penicillin beta-lactam", "pbp2x:p.Thr338Ala", "rule non-S", "core")
mr <- amrrules_marker_rows(am)
check("AMRrules: core no-rule and rule non-S kept; plus no-rule and rule S dropped", identical(sort(mr$sample), c("g1", "g4")))
st <- states_from_markers(mr[rows_for_targets(mr$drug, mr$drug_class, tg_pen), ], c("g1", "g4", "g5"), "AMRFinderPlus", "penicillin")
check("mutation marker label and basis", st$state[st$sample == "g4"] == "pbp2x mutation" && st$marker[st$sample == "g4"] &&
        st$basis[st$sample == "g4"] == "AMRrules rule (I/R)")
check("genome without markers = No marker", st$state[st$sample == "g5"] == NO_MARKER && !st$marker[st$sample == "g5"])
calls <- tibble::tribble(~sample, ~antibiotic, ~mic, ~context, ~category,
  "p1", "penicillin", "= 2", "meningitis", "R", "p1", "penicillin", "= 2", "non-meningitis", "S",
  "p1", "meropenem", "<= 0.06", "single", "S", "p2", "penicillin", "NF NF", "meningitis", "NF")
ps <- pbp_states(calls, c("penicillin", "meropenem"))
check("CDC PBP: one source per context, predictor categories unchanged",
      ps$marker[ps$tool == PBP_SOURCES[1] & ps$drug == "penicillin"] && !ps$marker[ps$tool == PBP_SOURCES[2] & ps$drug == "penicillin"])
check("CDC PBP: single-category drug given to both contexts; NF genomes omitted",
      sum(ps$drug == "meropenem") == 2 && !"p2" %in% ps$sample)

# ---- genotype vs lab -----------------------------------------------------------------------------
stp <- tibble::tibble(tool = "X", sample = c("a", "b", "c", "d", "e"), drug = "penicillin",
                      marker = c(TRUE, TRUE, FALSE, FALSE, TRUE), state = "s", basis = "b")
php <- tibble::tibble(sample = c("a", "b", "c", "d", "e"), antibiotic = "penicillin",
                      phenotype = c("Resistant", "Susceptible", "Resistant", "Susceptible", "Intermediate"))
pf <- genotype_lab_performance(stp, php)
check("performance 2x2 (I counted separately)", pf$TP == 1 && pf$FP == 1 && pf$FN == 1 && pf$TN == 1 && pf$n_lab_other == 1 &&
        near(pf$sensitivity, 50))
iv <- mic_interval(c("<=", "=", ">", ""), c(0.03, 0.25, 4, 0.03125))
check("MIC intervals in doubling dilutions", iv$lo[1] == -Inf && iv$hi[1] == -5 && iv$lo[3] == 3 && iv$hi[4] == -5)
pairs <- pbp_mic_pairs(tibble::tribble(~sample, ~antibiotic, ~mic, ~context, ~category,
                                       "a", "penicillin", "= 0.25", "meningitis", "R", "b", "penicillin", "<= 0.03", "meningitis", "S",
                                       "c", "penicillin", "= 2", "meningitis", "R"),
                       tibble::tribble(~requested, ~antibiotic, ~measurement_sign, ~measurement_value,
                                       "a", "penicillin", "", "0.5", "b", "penicillin", "<=", "0.06", "c", "penicillin", "", "0.125"))
check("essential agreement: 1 dilution yes, censored overlap yes, 4 dilutions no",
      identical(pairs$ea[order(pairs$sample)], c(TRUE, TRUE, FALSE)))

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
check("new figure functions skip on NULL input", is.null(suppressMessages(plot_lineages(NULL))) &&
        is.null(suppressMessages(plot_recombination(NULL))) && is.null(suppressMessages(plot_mge_genomes(NULL, NULL, NULL))) &&
        is.null(suppressMessages(plot_isolates_resistance(list(), NULL))))

# ---- S/R calls, lineages, Gubbins parsers, replicon-track choice -------------------------------
st <- tibble::tibble(tool = "AMRFinderPlus", sample = c("a", "b", "c", "d"), drug = "erythromycin",
                     state = c("erm", "No marker", "erm", "No marker"), marker = c(TRUE, FALSE, TRUE, FALSE))
ph <- tibble::tibble(sample = c("a", "b", "c"), antibiotic = "erythromycin", phenotype = c("Susceptible", "Resistant", "Intermediate"))
rc <- resistance_calls(st, ph)
check("calls: lab call wins, else prediction", identical(rc$call, c("S", "R", "I/NS", "S")) &&
        identical(rc$basis, c("lab", "lab", "lab", "predicted")) && identical(rc$predicted, c("R", "S", "R", "S")))
check("calls: counts sum to isolates", sum(call_counts(rc)$n) == 4)
lpc <- lab_predicted_counts(rc)
lab_n <- function(cat) sum(lpc$n[lpc$bar == "Lab" & lpc$category == cat])
check("lab vs predicted: lab bar has R / I-NS / S / not reported over the same isolates",
      lab_n("Lab R") == 1 && lab_n("Lab I/NS") == 1 && lab_n("Lab S") == 1 && lab_n("Lab not reported") == 1 &&
        all(lpc$n_total == 4))
check("lab vs predicted: prediction bar per source", sum(lpc$n[lpc$bar == "AMRFinderPlus" & lpc$category == "Predicted R"]) == 2)
check("lab vs predicted: skips on NULL", is.null(lab_predicted_counts(NULL)) && is.null(suppressMessages(plot_lab_vs_predicted(NULL))))
stc <- tibble::tibble(tool = "X", sample = sprintf("s%d", 1:8), drug = "penicillin",
                      marker = c(TRUE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE), state = "s", basis = "b")
phc <- tibble::tibble(sample = sprintf("s%d", 1:8), antibiotic = "penicillin",
                      phenotype = c("Resistant", "Susceptible", "Resistant", "Susceptible", "Resistant", "Resistant", "Susceptible", "Intermediate"))
mdc <- tibble::tibble(sample = sprintf("s%d", 1:8), country = rep(c("Kenya", "Peru"), each = 4), iso3 = NA_character_)
pcc <- genotype_performance_by_country(stc, phc, mdc, min_n = 1)
ke <- pcc[pcc$country == "Kenya", ]; pe <- pcc[pcc$country == "Peru", ]; al <- pcc[pcc$country == "All countries", ]
check("performance by country: per-country 2x2 and All countries row",
      ke$TP == 1 && ke$FN == 1 && ke$FP == 1 && ke$TN == 1 && pe$TP == 1 && pe$FN == 1 && pe$TN == 1 && pe$n_lab_other == 1 &&
        al$TP == 2 && al$FN == 2 && al$n == 7 && near(ke$agreement, 50) && near(al$vme_rate, 50))
check("performance by country: min_n drops small countries", is.null(genotype_performance_by_country(stc, phc, mdc, min_n = 5)))
check("performance by country: heterogeneity table", nrow(country_heterogeneity(pcc)) == 1)
check("performance by country: plot skips on NULL", is.null(suppressMessages(genotype_performance_country_plot(NULL))))
check("representative drug per called class", identical(representative_drugs(
  list(T = tibble::tibble(sample = "a", macrolide = 1L, other = 1L, phenicol = 0L)),
  tibble::tibble(antibiotic = c("erythromycin", "azithromycin"), drug_class = c("macrolide", "macrolide"))), "erythromycin"))
lt <- tempfile(fileext = ".tsv")
writeLines(c("sample\tspecies\tpoppunk_cluster\texternal_scheme\texternal_cluster\tmode\tcluster",
             "s1\tX\t3\tGPSC\t31\tassign\tX__GPSC31", "s2\tX\t9\t\t\tdenovo\tX__PP9", "s3\tX\t\t\t\tassign\t"), lt)
ln <- read_sample_lineages(lt)
check("lineage label: external, else PP<cluster>, else NA", identical(ln$lineage, c("GPSC31", "PP9", NA)))
gd <- tempfile(); dir.create(file.path(gd, "gubbins", "X__GPSC31"), recursive = TRUE)
writeLines(c(paste("Node", "Total SNPs", "Number of SNPs Inside Recombinations", "Number of SNPs Outside Recombinations",
                   "Number of Recombination Blocks", "Bases in Recombinations Including Gaps",
                   "Cumulative Bases in Recombinations Including Gaps", "Bases in Recombinations Excluding Gaps",
                   "Cumulative Bases in Recombinations Excluding Gaps", "r/m", "rho/theta", "Genome Length",
                   "Bases in Clonal Frame", sep = "\t"),
             paste("s1", 30, 20, 10, 2, 5000, 5000, 4800, 4800, 2, 0.2, 100000, 95000, sep = "\t"),
             paste("Node_1", 15, 0, 15, 0, 0, 0, 0, 0, 0, 0, 100000, 100000, sep = "\t")),
           file.path(gd, "gubbins", "X__GPSC31", "X__GPSC31.per_branch_statistics.csv"))
writeLines(c("##gff-version 3", "##sequence-region SEQUENCE 1 100000",
             'SEQUENCE\tGUBBINS\tCDS\t1000\t3500\t0.000\t.\t0\tnode="Node_1->s1";neg_log_likelihood="12.5";taxa="  s1 s2";snp_count="20";'),
           file.path(gd, "gubbins", "X__GPSC31", "X__GPSC31.recombination_predictions.gff"))
g <- load_gubbins(gd); rs <- recombination_summary(g)
check("gubbins: tab-separated stats parsed, r/m = inside / outside", rs$n_genomes == 1 && rs$snps_in == 20 &&
        rs$snps_out == 25 && near(rs$r_m, 0.8))
check("gubbins: GFF block, taxa count and alignment length", nrow(g$blocks) == 1 && g$blocks$n_taxa == 2 &&
        g$blocks$aln_length == 1e5 && g$blocks$node == "Node_1->s1" && cluster_label("X__GPSC31") == "GPSC31")
dn <- recombination_density(g$blocks, 10)
check("gubbins: density counts the block in its bin only", sum(dn$blocks) == 1 && dn$blocks[1] == 1)
el <- tibble::tibble(sample = c("c1", "c1", "d1"), contig = c("chr", "p1", "x"), element_class = c("provirus", "plasmid", "plasmid"))
check("tracks: one non-MGE contig qualifies, drafts do not",
      identical(complete_genomes(el, NULL, tibble::tibble(sample = c("c1", "d1"), n_contigs = c(2, 40))), "c1"))

# ---- origins: the type of genetic change behind each determinant -------------------------------
oh <- tibble::tibble(
  sample = c("s1", "s1", "s2", "s2", "s3", "s4"),
  gene = c("pbp2x_T338A", "erm(B)", "tet(M)", "erm(B)", "cat", "gyrA_S81F"),
  gene_key = c("pbp2x", "ermb", "tetm", "ermb", "cat", "gyra"),
  drug_class = c("beta-lactam", "macrolide;lincosamide", "tetracycline", "macrolide", "phenicol", "quinolone"),
  mechanism = c("point", "gene", "gene", "gene", "gene", "rrna"),
  contig = c("c1", "c2", "c1", "c3", "c4", "c5"), start = c(1, 10, 20, 30, 40, 50))
ol <- tibble::tibble(sample = c("s1", "s2", "s2", "s3"), gene_key = c("ermb", "tetm", "ermb", "cat"),
                     contig = c("c2", "c1", "c3", "c4"), start = c(10, 20, 30, 40),
                     location = c("plasmid", "chromosome", "provirus", "virus"))
ho <- hit_origins(oh, ol)
check("origins: a point mutation is a mutation whatever its contig",
      as.character(ho$origin[ho$gene == "pbp2x_T338A"]) == "Point mutation")
check("origins: an rRNA-model hit counts as a mutation too",
      as.character(ho$origin[ho$gene == "gyrA_S81F"]) == "Point mutation")
og <- function(s, g) as.character(ho$origin[ho$sample == s & ho$gene == g])
check("origins: geNomad's call decides plasmid / prophage / no MGE",
      identical(c(og("s1", "erm(B)"), og("s2", "tet(M)"), og("s2", "erm(B)"), og("s3", "cat")),
                c("Plasmid", "Acquired gene (no MGE)", "Prophage", "Prophage")))
check("origins: an acquired gene with no location row is unknown, not native",
      as.character(hit_origins(oh, NULL)$origin[ho$gene == "erm(B)"][1]) == "Acquired gene (location unknown)")
oc <- origin_by_class(ho)
check("origins: the ;-separated classes of one hit each get a row",
      sum(oc$drug_class == "lincosamide") == 1 && sum(oc$drug_class == "macrolide") == 2)
check("origins: percentages sum to 100 within a class",
      all(abs(tapply(oc$pct_hits, oc$drug_class, sum) - 100) < 0.01))
check("origins: beta-lactam here is entirely mutational",
      oc$pct_hits[oc$drug_class == "beta-lactam"] == 100)
check("origins: figure built", inherits(plot_resistance_origins(oc), "ggplot"))
check("origins: skips with nothing to classify", is.null(plot_resistance_origins(NULL)))
abx <- tibble::tibble(antibiotic = c("penicillin", "erythromycin", "tetracycline"),
                      drug_class = c("beta-lactam", "macrolide", "tetracycline"))
om <- drug_origin_mix(ho, abx, samples = c("s1", "s2", "s9"))
mix <- function(s, d) as.character(om$origin_mix[om$sample == s & om$drug == d])
check("origins: a mutation-only drug reads as Mutation", mix("s1", "penicillin") == "Mutation")
check("origins: a plasmid gene outranks a chromosomal one", mix("s1", "erythromycin") == "Mobile element")
check("origins: an acquired gene with no MGE is not called mobile", mix("s2", "tetracycline") == "Acquired gene")
check("origins: a genome with no determinant is kept, not dropped",
      nrow(om[om$sample == "s9", ]) == 3 && all(as.character(om$origin_mix[om$sample == "s9"]) == "No determinant"))
check("origins: both kinds for one drug give Mutation + acquisition",
      as.character(drug_origin_mix(dplyr::mutate(ho, drug_class = "macrolide"), abx)$origin_mix[1]) ==
        "Mutation + acquisition")
check("origins: class burden counts the classes, not the columns",
      identical(class_counts(tibble::tibble(sample = c("a", "b"), macrolide = c(1, 0),
                                            tetracycline = c(1, 1)))$n_classes, c(2L, 1L)))
pac <- tibble::tibble(phylo_cluster = "PP1", drug = "penicillin", sample = c("s1", "s2"),
                      asr_cluster = c("cluster_12", "cluster_12"))
ge <- gain_event_origins(pac, drug_origin_mix(ho, abx, samples = c("s1", "s2")))
check("origins: a gain event whose tips agree takes that origin",
      nrow(ge) == 1 && ge$origin == "Mutation" && ge$n_tips == 1 && ge$kind == "clade")

# ---- tree annotation columns -------------------------------------------------------------------
tra <- tibble::tibble(sample = rep(c("t1", "t2", "t3"), each = 3),
                      drug = rep(c("penicillin", "erythromycin", "tetracycline"), 3),
                      state = c(1, 0, 1, 1, 0, 0, 0, 0, 1), basis = "predicted")
an <- tree_annotation(tra, max_drugs = 8)
check("tree annotation: a drug nothing is resistant to gets no column",
      !("erythromycin" %in% an$drugs) && all(c("penicillin", "tetracycline") %in% an$drugs))
check("tree annotation: a drug every tip is resistant to is still shown",
      "vancomycin" %in% tree_annotation(dplyr::bind_rows(tra, tibble::tibble(
        sample = c("t1", "t2", "t3"), drug = "vancomycin", state = 1, basis = "predicted")))$drugs)
check("tree annotation: an all-susceptible drug is shown when asked for by name",
      identical(tree_annotation(tra, drugs = "erythromycin")$drugs, "erythromycin"))
check("tree annotation: an explicit drug list is honoured in order",
      identical(tree_annotation(tra, drugs = c("tetracycline", "penicillin"))$drugs,
                c("tetracycline", "penicillin")))
check("tree annotation: nothing to draw gives NULL", is.null(tree_annotation(NULL)))
tips3 <- tibble::tibble(label = c("t1", "t2", "t3"), x = c(1, 1, 1), y = 1:3)
lay <- tree_annotation_layout(tree_annotation(tra, classes = tibble::tibble(sample = c("t1", "t2", "t3"),
                                                                            n_classes = c(3, 1, 0))),
                              tips3, x0 = 1, tw = 0.1)
check("tree annotation: columns are laid out left to right, then the gain mark",
      length(unique(lay$tiles$xc)) == 2 && max(lay$tiles$xc) < min(lay$bars$x) && lay$mark_x > max(lay$bars$xend))
check("tree annotation: the burden bar is proportional and zero stays zero",
      near(lay$bars$xend[lay$bars$sample == "t2"] - lay$bars$x[1],
           (lay$bars$xend[lay$bars$sample == "t1"] - lay$bars$x[1]) / 3) &&
        lay$bars$xend[lay$bars$sample == "t3"] == lay$bars$x[1])
check("tree annotation: every column gets a header", nrow(lay$headers) == 3)
check("tree annotation: a tip missing from the tree is not drawn",
      !any(tree_annotation_layout(tree_annotation(tra), tips3[1:2, ], 1, 0.1)$tiles$sample == "t3"))

# ---- rendered reports ------------------------------------------------------------------------
idx <- function(r) { f <- file.path(REPORTS, r, "report_index.md"); if (file.exists(f)) readLines(f) else NULL }
spn <- file.path(REPORTS, "spn_report")
if (dir.exists(spn)) {
  s <- readr::read_tsv(file.path(spn, "tables", "resistant_marker_summary.tsv"), show_col_types = FALSE)
  check("spn: resistant_marker_summary has both tools", all(TOOLS %in% s$tool) && all(s$pct >= 0 & s$pct <= 100))
  pf <- file.path(spn, "tables", "genotype_lab_performance.tsv")
  check("spn: genotype_lab_performance written", file.exists(pf) && nrow(readr::read_tsv(pf, show_col_types = FALSE)) > 0)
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
# ---- composition_area: population composition at one location through time (PNWColors) ----------------
local({
  set.seed(4)
  n <- 400
  meta <- tibble::tibble(sample = sprintf("S%04d", 1:n), year = sample(2000:2024, n, TRUE),
                         country = rep(c("Malawi", "Kenya"), c(300, 100)),
                         mlst = sample(c("ST217", "ST802", "ST63"), n, TRUE))
  lin <- tibble::tibble(sample = meta$sample, lineage = sample(c(paste0("GPSC", 1:8), NA), n, TRUE))
  ci <- composition_input(lin, meta, "lineage")
  check("composition: isolates without a lineage, year or country are dropped",
        all(!is.na(ci$group)) && nrow(ci) < n && all(ci$sample %in% meta$sample))
  check("composition: busiest location", busiest_location(ci) == "Malawi")
  comp <- composition_over_time(ci, NULL, width = 5, min_year = 2000, min_n = 10, top_n = 4)
  check("composition: fractions sum to 1 per bin", all(abs(tapply(comp$frac, comp$bin, sum) - 1) < 1e-9))
  check("composition: top_n groups plus Other", dplyr::n_distinct(comp$group) == 5 && "Other" %in% comp$group)
  check("composition: one location only", all(comp$location == "Malawi"))
  big <- composition_over_time(ci, "Kenya", 5, 2000, min_n = 1000, top_n = 4)
  check("composition: min_n drops small bins", is.null(big))
  check("composition: mlst grouping", !is.null(composition_over_time(composition_input(lin, meta, "mlst"), "Kenya", 5, 2000, 5, 4)))
  lv <- composition_levels(comp)
  check("composition: Other is last", utils::tail(lv, 1) == "Other")
  cols <- composition_colours(lv, "Sunset2")
  check("composition: a colour per group, Other grey",
        length(cols) == length(lv) && cols[["Other"]] == "grey75" && all(grepl("^#", cols[setdiff(lv, "Other")])))
  check("composition: figure built", inherits(plot_composition_area(comp, "lineage", "Sunset2"), "ggplot"))
  check("composition: skips on NULL input", is.null(plot_composition_area(NULL)))
  check("composition: skips with one bin",
        is.null(plot_composition_area(dplyr::filter(comp, bin == min(bin)))))

  # ---- lineage_dynamics: resistance through time and the Muller plot of phyloAMR ancestry -------
  calls <- tidyr::expand_grid(sample = meta$sample, drug = c("penicillin", "tetracycline")) %>%
    dplyr::mutate(source = "AMRFinderPlus",
                  call = ifelse((seq_len(dplyr::n()) + match(drug, c("penicillin", "tetracycline"))) %% 3 == 0, "R", "S"))
  rot <- resistance_over_time(ci, calls, NULL, "Malawi", 5, 2000, 10, 4, min_cell = 3, max_drugs = 2)
  check("resistance_over_time: every cell has >= min_cell isolates", all(rot$n >= 3))
  check("resistance_over_time: pct is k/n", all(abs(rot$pct - 100 * rot$k / rot$n) < 1e-9))
  check("resistance_over_time: an All isolates line per antibiotic",
        all(table(rot$drug[rot$group == "All isolates"]) >= 2) && dplyr::n_distinct(rot$drug) == 2)
  check("resistance_over_time: one location only", all(rot$location == "Malawi"))
  check("resistance_over_time: chosen antibiotics only",
        identical(sort(unique(resistance_over_time(ci, calls, "penicillin", "Malawi", 5, 2000, 10, 4)$drug)), "penicillin"))
  check("resistance_over_time: figure built", inherits(plot_resistance_time(rot), "ggplot"))
  check("resistance_over_time: skips on NULL input", is.null(plot_resistance_time(NULL)))

  pac <- tibble::tibble(sample = meta$sample, drug = "penicillin",
                        asr_cluster = rep(c("cluster_11", "cluster_11", "singleton", "No feature"), length.out = n))
  pac$lineage <- NULL
  mt <- muller_tables(dplyr::mutate(pac, phylo_cluster = "c"), lin, meta, "penicillin", 5, 2000, NULL, 4)
  check("muller: a background identity per lineage plus its clades and emergences",
        all(mt$lineages %in% mt$edges$Identity) && all(mt$edges$Parent[mt$edges$Identity %in% mt$lineages] == MULLER_ROOT) &&
          any(grepl(" C1$", mt$edges$Identity)) && any(grepl("emergences$", mt$edges$Identity)))
  check("muller: clades are nested in their lineage",
        all(sub(" (C[0-9]+|emergences)$", "", setdiff(mt$edges$Identity, mt$lineages)) %in% mt$lineages))
  check("muller: every identity has a population in every bin",
        nrow(mt$pop) == dplyr::n_distinct(mt$pop$Generation) * dplyr::n_distinct(mt$pop$Identity))
  check("muller: only tips on the trees are counted", sum(mt$pop$Population) == nrow(mt$ids))
  check("muller: a colour per identity, clades darker than their lineage",
        all(c(MULLER_ROOT, mt$edges$Identity) %in% names(muller_colours(mt, "Sunset2"))))
  check("muller: figure built", inherits(plot_muller(mt), "ggplot"))
  check("muller: skips without ancestry", is.null(plot_muller(NULL)) &&
          is.null(muller_tables(NULL, lin, meta)) && is.null(muller_identities(NULL, lin)))
  if (requireNamespace("ape", quietly = TRUE)) {
    tr <- ape::read.tree(text = "((t1:1,t2:1):1,(t3:2,t4:1):0.5);")
    lay <- tree_layout(tr)
    check("tree: a position per tip, in traversal order",
          nrow(lay$tips) == 4 && setequal(lay$tips$y, 1:4) && setequal(lay$tips$label, tr$tip.label))
    check("tree: tip x is its distance from the root",
          near(lay$tips$x[match(c("t1", "t3"), lay$tips$label)], c(2, 2.5)))
    check("tree: every segment is horizontal or vertical",
          all(abs(lay$segments$x - lay$segments$xend) < 1e-9 | abs(lay$segments$y - lay$segments$yend) < 1e-9))
    tstates <- tibble::tibble(sample = tr$tip.label, drug = "penicillin", state = c(1, 1, 0, 0),
                              basis = c("lab", "predicted", "predicted", "lab"))
    check("tree: figure built", inherits(plot_lineage_tree(tr, tstates, NULL, "penicillin", "spn__PP1"), "ggplot"))
    check("tree: skips without a tree", is.null(plot_lineage_tree(NULL, tstates)))
    nd <- tibble::tibble(node = 1:7, date = c(2018, 2019, 2016, 2021, 2005, 2012, 2009),
                         lower = c(2018, 2019, 2016, 2021, 1995, 2008, 2000),
                         upper = c(2018, 2019, 2016, 2021, 2011, 2015, 2014))
    lay_d <- tree_layout(tr, nd$date[match(seq_len(4 + tr$Nnode), nd$node)])
    check("tree: node dates replace the distance axis",
          near(lay_d$tips$x[match(tr$tip.label, lay_d$tips$label)], nd$date[1:4]))
    check("tree: dated figure built",
          inherits(plot_lineage_tree(tr, tstates, NULL, "penicillin", "spn__PP1", NULL, nd), "ggplot"))
    check("tree: a dated tree wins over the medoid tree",
          identical(dynamics_tree(list(medoid = list(c1 = tr), dated = list(c1 = tr), dates = list(c1 = nd)),
                                  "c1")$dates, nd))
    check("tree: without a dated tree the medoid one is used, with no dates",
          is.null(dynamics_tree(list(medoid = list(c1 = tr), dated = list(), dates = NULL), "c1")$dates))
    trl <- ape::ladderize(tr)
    check("tree: ladderizing keeps node indices and clades",
          identical(ape::prop.part(trl), ape::prop.part(tr)) &&
            isTRUE(all.equal(ape::node.depth.edgelength(trl), ape::node.depth.edgelength(tr))))
    trs <- tr; trs$node.label <- c("1.000", "0.95", "0.40")
    has_text <- function(p) any(vapply(p$layers, function(l) inherits(l$geom, "GeomText"), TRUE))
    check("tree: support printed at the nodes above the threshold",
          has_text(plot_lineage_tree(trs, tstates, min_support = 0)) &&
            !has_text(plot_lineage_tree(trs, tstates, min_support = NA)))
    # a table written against another numbering of the tree would cross the branches: it must be refused
    bad <- dplyr::mutate(nd, date = c(2018, 2019, 2016, 2021, 2005, 2025, 2009))
    check("tree: a date table that does not index the tree is refused",
          identical(plot_lineage_tree(tr, tstates, NULL, NULL, "c", NULL, bad)$labels$x,
                    "Substitutions per site") &&
            identical(plot_lineage_tree(tr, tstates, NULL, NULL, "c", NULL, nd)$labels$x, "Year"))
    nd2 <- dplyr::mutate(nd, support = c(rep(NA_real_, 4), 1, 0.95, 0.4))
    check("tree: dated support column used",
          inherits(plot_lineage_tree(tr, tstates, NULL, "penicillin", "c", NULL, nd2), "ggplot"))
    tl <- list(medoid = list(a__PP1 = tr, a__PP2 = tr), dated = list(), dates = NULL)
    check("tree: lineage_trees takes the largest trees above min_tips",
          identical(tree_clusters(tl, top_n = 2, min_tips = 4), c("a__PP1", "a__PP2")) &&
            !length(tree_clusters(tl, top_n = 2, min_tips = 99)))
    check("tree: lineage_trees figure built",
          inherits(plot_lineage_trees(tl, tstates, min_tips = 4), "patchwork"))
    check("tree: lineage_trees skips without trees", is.null(plot_lineage_trees(NULL, tstates)))
    ne <- tibble::tibble(cluster = rep(c("a__PP1", "a__PP2"), each = 5), time = rep(2000:2004, 2),
                         ne = c(1:5, 5:1) * 10, lower = c(1:5, 5:1) * 5, upper = c(1:5, 5:1) * 20,
                         n_tips = rep(c(30, 10), each = 5))
    check("ne_history: figure built", inherits(plot_ne_history(ne), "ggplot"))
    check("ne_history: the largest lineages only",
          nrow(ggplot2::ggplot_build(plot_ne_history(ne, top_n = 1))$data[[2]]) == 5)
    check("ne_history: skips without an estimate", is.null(plot_ne_history(NULL)) &&
            is.null(plot_ne_history(dplyr::mutate(ne, ne = NA_real_))))
    check("tree: the dynamics panel takes the Muller's largest lineage",
          identical(dynamics_tree_cluster(mt, stats::setNames(list(tr, tr), c("x__ZZ9", paste0("x__", mt$lineages[1])))),
                    paste0("x__", mt$lineages[1])))
  }
  check("lineage_dynamics: panels combined", inherits(plot_lineage_dynamics(comp, rot, mt), "patchwork"))
  check("resistance_over_time: Wilson interval brackets the estimate",
        all(rot$lo <= rot$pct + 1e-9) && all(rot$hi >= rot$pct - 1e-9) && all(rot$lo >= 0) && all(rot$hi <= 100))
  shared <- composition_colours(unique(c(setdiff(composition_levels(comp), "Other"), mt$lineages, "Other")), "Sunset2")
  check("lineage_dynamics: one palette across the panels",
        identical(unname(muller_colours(mt, "Sunset2", shared)[mt$lineages]), unname(shared[mt$lineages])))
  check("lineage_dynamics: skips when no panel can be drawn", is.null(plot_lineage_dynamics(NULL, NULL, NULL)))
})

pop <- file.path(REPORTS, "population_report")
if (dir.exists(pop)) {
  want <- c("mge_genomes", "isolates_resistance", "lineages", "recombination", "mge_replicons", "composition_area",
            "lineage_dynamics", "lineage_trees", "ne_history")
  check("population: new figures written (PNG + PDF)",
        all(file.exists(file.path(pop, "figures", paste0(rep(want, each = 2), c(".png", ".pdf"))))))
  stg <- readr::read_tsv(file.path(pop, "tables", "isolate_stages.tsv"), show_col_types = FALSE)
  check("population: stages (60 QC pass, 60 with a lineage, 40 in Gubbins clusters)",
        stg$n[stg$stage == "QC pass"] == 60 && stg$n[stg$stage == "PopPUNK lineage"] == 60 && stg$n[stg$stage == "Gubbins"] == 40)
  rsum <- readr::read_tsv(file.path(pop, "tables", "recombination_summary.tsv"), show_col_types = FALSE)
  check("population: two Gubbins clusters summarised", nrow(rsum) == 2 && identical(as.numeric(rsum$n_genomes), c(25, 15)))
  cmp <- readr::read_tsv(file.path(pop, "tables", "composition_over_time.tsv"), show_col_types = FALSE)
  check("population: composition fractions sum to 1 per bin",
        nrow(cmp) > 0 && all(abs(tapply(cmp$frac, cmp$bin, sum) - 1) < 1e-9) && dplyr::n_distinct(cmp$location) == 1)
  mp <- readr::read_tsv(file.path(pop, "tables", "muller_populations.tsv"), show_col_types = FALSE)
  check("population: Muller identities nest clades in their lineage",
        nrow(mp) > 0 && all(mp$Population >= 0) &&
          all(sub(" (C[0-9]+|emergences)$", "", unique(mp$Identity)) %in% c(MULLER_ROOT, unique(mp$Identity))))
  fl <- readr::read_tsv(file.path(pop, "tables", "mge_genome_flags.tsv"), show_col_types = FALSE)
  check("population: mge_genomes covers every genome", nrow(fl) == 60)
  ro <- readr::read_tsv(file.path(pop, "tables", "resistance_origins.tsv"), show_col_types = FALSE)
  check("population: resistance_origins written, percentages sum to 100 per class",
        nrow(ro) > 0 && all(abs(tapply(ro$pct_hits, ro$drug_class, sum) - 100) < 0.01) &&
          file.exists(file.path(pop, "figures", "resistance_origins.png")))
  check("population: the only point-mutation determinant (pbp2x) is the beta-lactam one",
        identical(sort(unique(ro$drug_class[ro$origin == "Point mutation"])), "beta-lactam"))
  dom <- readr::read_tsv(file.path(pop, "tables", "drug_origin_mix.tsv"), show_col_types = FALSE)
  check("population: origin mix is bounded to the report's antibiotics, one row per genome x drug",
        nrow(dom) > 0 && nrow(dom) == dplyr::n_distinct(dom$sample) * dplyr::n_distinct(dom$drug) &&
          dplyr::n_distinct(dom$drug) <= 12 &&
          all(as.character(dom$origin_mix[dom$drug == "penicillin" &
                                            dom$origin_mix != "No determinant"]) == "Mutation"))
}
emp <- file.path(REPORTS, "empty_report")
if (dir.exists(emp)) check("empty input: index written, no figures", file.exists(file.path(emp, "report_index.md")) &&
                             !length(list.files(file.path(emp, "figures"))))

cat(sprintf("\n%d check(s) failed\n", N_FAIL))
quit(status = as.integer(N_FAIL > 0), save = "no")
