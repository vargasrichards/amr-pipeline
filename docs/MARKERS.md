# Genotype states and genotype–phenotype comparison

The report compares each genome's genotype with its laboratory phenotype (BV-BRC AST). The genotype
"state" of a genome for an antibiotic comes only from published, versioned sources that the pipeline pins
and records. The pipeline itself contains **no hand-written genotype → phenotype rules**; the earlier
`assets/marker_sets/` regex tables were removed for this reason.

| Source | Applies to | What decides a marker | Pinned by | Recorded in |
|---|---|---|---|---|
| **AMRrules** (ESGEM-AMR Working Group; [AMRverse/AMRrules](https://github.com/AMRverse/AMRrules), GPL-3.0) | AMRFinderPlus calls, every species | expert rule says I or R (`rule non-S`); calls without a rule count only if AMRFinderPlus puts them in its **core** AMR scope; `rule S` (wild type, susceptible) never counts | `amrrules_version` (v1.0.1) | `amrrules/amrrules_version.txt` (URLs + sha256) |
| **AMRFinderPlus → CARD drug mapping** | AMRFinderPlus calls | AMRrules' own `amrfp_to_card_drugs_classes.txt` (AMRFinderPlus `Subclass` → CARD drug / class) | same release | same |
| **CARD drug class** | RGI hits | RGI's `Drug Class` (CARD's class-level annotation of the model, `tool_class` in `rgi_hits.tsv`): a passing hit is a marker for every antibiotic in a listed CARD class. CARD 4.x models carry no drug-level annotation (RGI 6.0.8 leaves `Antibiotic` empty), so RGI markers are class-level and broader than AMRFinderPlus/AMRrules ones | `card_version` | `rgi/rgi_version.txt` |
| **CDC PBP predictor** (Li et al. 2016 *mBio* 7:e00756-16; Li et al. 2017 *BMC Genomics* 18:621; [GlobalPneumoSeq/spn-pbp-amr](https://github.com/GlobalPneumoSeq/spn-pbp-amr), as used by the GPS Pipeline and Pathogenwatch) | *S. pneumoniae*: penicillin, amoxicillin, meropenem, cefotaxime, ceftriaxone, cefuroxime | the predictor's own S/I/R call (marker = I or R), separately for each breakpoint context it reports (meningitis, non-meningitis); drugs with a single call are given to both | `spn_pbp_version` (20260916) | `spn_pbp/spn_pbp_version.txt` (URL + sha256) |

## AMRrules

* `AMRFINDER_ORGANISM` always runs AMRFinderPlus with `--print_node`, which AMRrules needs.
* `AMRRULES_DB` (`bin/provision_amrrules.py`) builds an offline copy of the engine: the AMRrules release
  tarball (rules cleaned exactly as upstream `copy_rules.py`), `ReferenceGeneHierarchy.txt` **of the
  AMRFinderPlus database version in use** (NCBI FTP), and the CARD ontology/data version AMRrules itself
  uses (4.0.1). Upstream `amrrules --download-resources` would instead fetch the *latest* NCBI files.
* `AMRRULES` (`bin/run_amrrules.py`) runs the unmodified engine (`--no-rule-interpretation none`,
  `--annot-opts full`) on all genomes and writes `amrrules_interpreted.tsv`, `amrrules_genome_summary.tsv`,
  the long form `amrrules_markers.tsv` (one row per sample × drug/class × marker with its `basis` and the
  AMRFinderPlus `Scope` of the call), `amrrules_coverage.tsv` and `card_drugs.tsv`. The engine's own per-genome
  predictions (`amrrules_genome_summary.tsv`) are copied into the report as table `amrrules_genome_summary`.
* Species without an AMRrules ruleset (e.g. *S. pneumoniae* in v1.0.1) are run with a single placeholder rule
  whose variation type can never match a call, because the engine only accepts organisms named in a rule. The
  engine then only maps calls to CARD drugs and lists every call as `no rule`. `amrrules_coverage.tsv` says
  which ruleset each species used (`none` = mapping only).
* Multidrug flag: for species with a ruleset, a call whose every matched rule says clinical category `S` does not
  count towards `multidrug_3plus` in `amrfinder_genome_summary.tsv` (docs/CONTRACT.md). AMRrules gives one rule per
  drug, so this needs the call to be susceptible for every drug it has a rule for; a call an expert rule makes I or R
  for any drug still counts. The call itself stays in the hit, presence and class tables, and `classes`/`n_classes`
  still list its classes. For species without a ruleset nothing is dropped, so the flag keeps its old meaning there.
* Intrinsic calls: for species with a ruleset, an AMRFinderPlus call is `scope = intrinsic` (filtered from
  presence tables and prevalence figures) when every AMRrules rule it matches says gene context `core` and
  phenotype `wildtype`. `assets/intrinsic_genes.tsv` is used only for species without a ruleset and for RGI.
* AMRrules v1.0.1 coverage is uneven: for *S. aureus* it has 64 rules, all for core genes (efflux pumps and
  regulators, wild type). Acquired genes such as *mecA*, *erm* or *gyrA*/*grlA* mutations therefore appear as
  `no rule` and count as markers because they are AMRFinderPlus core-scope calls. Rules for acquired
  determinants will arrive with future AMRrules releases; raising `amrrules_version` picks them up.

## Matching a laboratory antibiotic to markers

Laboratory names are resolved to CARD drugs (`card_drugs.tsv`): exact CARD name, then `/` or `_` read as `-`,
then CARD exact synonyms, then `assets/amrplots/antibiotic_aliases.tsv` (name crosswalk only, each row with its
reason, e.g. `penicillin` → `benzylpenicillin`). The resolution of every antibiotic is written to
`report/tables/antibiotic_card_map.tsv`; antibiotics that do not resolve get no genotype state.

A marker row applies to an antibiotic when its CARD drug is the antibiotic itself (or, for a CARD mixture
without a β-lactamase-inhibitor component, one of its `has_part` components), or when it is a class-level row
(`(all)` / `-`) naming a CARD class the antibiotic belongs to (`is_a` ancestors). Rows naming a *different*
drug of the same class are **not** used (e.g. AMRFinderPlus maps *mecA* to methicillin, so it is not a marker
for oxacillin or cefoxitin unless a source states it).

## Comparison with the laboratory

* `genotype_lab_performance.tsv` / figure `genotype_performance`: per source × antibiotic, TP/FN/FP/TN
  against laboratory **Resistant** (positive) and **Susceptible** (negative); Intermediate/Nonsusceptible
  calls are counted (`n_lab_other`) but not reclassified. Sensitivity, specificity, PPV and NPV with Wilson 95%
  intervals.
* `pbp_mic_agreement.tsv` / figure `pbp_mic_agreement`: CDC PBP predicted MIC vs laboratory MIC
  (`bvbrc_amr_phenotypes.tsv`) for the same genome and drug. Essential agreement = within one doubling
  dilution, treating `<=`/`>=` values as open intervals; genomes with conflicting lab MICs are excluded.
  `pbp_mic_pairs.tsv` lists every pair.
* Laboratory categories in BV-BRC come from different laboratories and breakpoint versions; the categorical
  comparison of the CDC calls is therefore shown for both breakpoint contexts, and the MIC comparison is
  independent of breakpoints.
