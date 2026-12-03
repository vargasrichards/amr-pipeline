# Plotting track

Owns: `assets/amrplots/**`, `assets/marker_sets/`, `bin/make_report.R`, `modules/report.nf`, `tests/plotting/`,
`docs/tracks/plotting.md`.

## Files
| File | Role |
|---|---|
| `bin/make_report.R` | CLI driver: `--outdir` (CONTRACT layout or flat staged tables) → `report/figures/*.png+pdf`, `report/tables/*.tsv`, `report/report_index.md`. `--help` lists all flags. |
| `assets/amrplots/R/*.R` | Species-agnostic module (see `assets/amrplots/README.md`): readers, Wilson/kappa, marker states, QC, AMR, concordance, MGE, maps, phenotype comparisons, report runner. |
| `assets/amrplots/antibiotics.tsv` | Antibiotic → label → harmonised drug class(es) (table, not code). |
| `assets/marker_sets/Streptococcus_pneumoniae.tsv` (+ README) | Pneumococcal genotype states ported from the verified `CARD/amrplots/R/markers.R`. |
| `modules/report.nf` | `REPORT` process. |
| `tests/plotting/` | Fixture builder, unit/regression tests, runner, Nextflow harness (README there). |

## Process interface

```groovy
include { REPORT } from './modules/report.nf'

process REPORT {
    label 'process_low'                     // 2 CPU, 4 GB, 4 h (conf/base.config); observed ~25 s, <1 GB for 8,355 genomes
    publishDir "${params.outdir}", mode: params.publish_mode
    input:
    path tables, stageAs: 'tables/*'       // flat list of CONTRACT tables (distinct basenames; no per_genome/ files)
    path amrplots                          // file("${projectDir}/assets/amrplots")
    path marker_sets                       // file("${projectDir}/assets/marker_sets")
    output:
    path 'report/figures/*',       emit: figures, optional: true
    path 'report/tables/*',        emit: tables,  optional: true
    path 'report/report_index.md', emit: index
    path 'report/report.log',      emit: log
}
```

Suggested wiring in `main.nf` (Integration owns it): collect whichever of these exist and call REPORT once.
```groovy
if (params.run_report) {
    report_tables = channel.empty()
        .mix(candidates, qc_summary, metadata, phenotypes,               // discover/, qc/, metadata/
             AMRFINDER_COLLATE.out.hits, .presence, .class_presence, .genome_summary,
             RGI_COLLATE.out.hits, ..., GENOMAD_COLLATE.out.elements, .summary,
             AMR_LOCATIONS.out.table, COMPARE_TOOLS.out.class_conc, .gene_conc, .discordant)
        .collect()
    REPORT(report_tables, file("${projectDir}/assets/amrplots"), file("${projectDir}/assets/marker_sets"))
}
```
Any subset works; absent inputs only skip figures (listed as `skipped` in `report_index.md`).

**Params read:** `species` (selects `assets/marker_sets/<species_key>.tsv`; if null, the most common species in
qc_summary is used), `report_min_n`, `report_bin_years`, `min_completeness`, `max_contamination` (lines drawn in
qc_overview), `outdir`, `publish_mode`. Other thresholds keep their `make_report.R` defaults (min_res 5,
map min genomes 20, map min tested 10, top genes 30, `--fix-us-georgia false`).

**Software.** conda (in the module; Integration may move it to `conf/base.config`):
`conda-forge::r-base>=4.4 r-tidyverse=2.0.0 r-sf=1.1 r-rnaturalearth=1.2.0 r-rnaturalearthdata=1.0.0
r-countrycode=1.9.0 r-patchwork=1.3.2 r-ggnewscale=0.5.2 r-ggh4x=0.3.1 r-ggrepel=0.9.8` (versions = the tested
local env, R 4.5.3, all conda-forge). **Container:** none published combines these packages; with
`-profile singularity/apptainer` build one from the conda directive with Wave (`wave.enabled = true`,
`wave.strategy = 'conda'`) or set `withName: REPORT { container = '<image>' }`. Not tested here.

## Figures
`qc_overview`, `amr_classes`, `amr_genes`, `concordance`, `mge_overview`, `mge_replicons`, `map_overview`,
`map_classes_<tool>`, `map_phenotype`, `trend_by_country`, `resistant_states` (inputs and panels in
`assets/amrplots/README.md`). Tables: `qc_status_counts`, `class_prevalence`, `gene_prevalence`,
`multidrug_distribution`, `class_concordance`, `gene_concordance`, `amr_location_counts`, `country_summary`,
`country_nonsusceptible`, `genotype_states`, `resistant_marker_summary`, `frequency_by_country_bin`,
`resistant_state_shares`. House style: no in-figure titles/captions, bold uppercase tags, black text, Wilson 95%
intervals, PNG 300 dpi + cairo PDF.

## Tests run (2026-12-03, macOS, R 4.5.3, Nextflow 26.10.7)

| Command | Observed result |
|---|---|
| `Rscript tests/plotting/make_fixtures.R --card-dir .. --mobile-dir ../../mobile` | spn: 8,355 genomes; amrfinder_hits 38,728 rows; rgi_hits 53,398 rows (36,595 pass); phenotypes 13,344 rows. kpn: 1 genome, 20 AMRFinderPlus hits, 12 geNomad elements, 18 AMR locations. ~7 s. |
| Fixture vs verified matrices (R check) | RGI presence = `analysis_curated_meta/presence_absence_gene.tsv` (36,536 pairs), AMRFinderPlus presence = `analysis_amrfinder/presence_absence_element.tsv` (30,367 pairs); 0 differences each. |
| `bin/make_report.R --outdir tests/plotting/fixtures/spn --species "Streptococcus pneumoniae" --fix-us-georgia true` | 10 figures written, 2 skipped (no geNomad), 12 tables, ~20 s; 90 Georgia records recoded. |
| `resistant_marker_summary.tsv` (spn), % lab-resistant with marker RGI / AMRFinderPlus | penicillin 0.0 / 98.1 (n=756), erythromycin 70.5 / 97.0 (576), tetracycline 95.2 / 95.2 (538), clindamycin 99.1 / 99.1 (116), chloramphenicol 61.6 / 61.6 (151), co-trimoxazole 0.0 / 0.0 (2,131): all equal the verified values. |
| same, `--marker-sets <empty dir>` (drug_class defaults) | runs; RGI erythromycin 95.0% (intrinsic RlmA(II) counted; filtered once `intrinsic_genes.tsv` marks it), 8 antibiotics. |
| `bin/make_report.R --outdir tests/plotting/fixtures/kpn` | 5 figures written (qc, amr_classes, amr_genes, mge_overview, mge_replicons), 5 skipped (one tool, no country, no lab phenotypes). |
| `bin/make_report.R --outdir tests/plotting/out/empty_in` | exit 0; 0 figures, 10 skipped, index written. |
| `bin/make_report.R --outdir tests/data` (Retrieval track example tables) | qc_overview and map_overview written from the real candidates.tsv / qc_summary.tsv (12 genomes). |
| `bash tests/plotting/run_tests.sh` | 41 checks ok, 0 failed. |
| `nextflow lint modules/report.nf tests/plotting/report_test.nf` | 2 files had no errors. |
| `nextflow run tests/plotting/report_test.nf -stub` | REPORT completed; stub index and files published. |
| `nextflow run tests/plotting/report_test.nf --fixture fixtures/kpn` | REPORT completed: 5 figures (10 files). |
| `nextflow run tests/plotting/report_test.nf --fixture fixtures/spn --species "Streptococcus pneumoniae"` | REPORT completed from flat-staged tables: 10 figures (20 files); erythromycin RGI 70.5 / AMRFinderPlus 97.0, penicillin 0 / 98.1. |

Notes: Nextflow was run with `NXF_HOME=tests/plotting/out/nf/home NXF_OFFLINE=true` because `~/.nextflow` is not
readable from the test sandbox, and with the local `r` env on PATH (no conda profile). Every rendered PNG was
inspected; fixes applied for overlaps (axis breaks, strip widths, legend grouping, label compaction).

## Known limits
- Fixture `candidates.tsv`/`qc_summary.tsv` are recomputed from reported metadata, not produced by the Retrieval
  track; compare/ tables are absent in fixtures, so concordance is computed in R (same CONTRACT columns).
- The Annotation track's `tests/data/annotation_example/` did not exist when the track finished; `run_tests.sh`
  reports on it automatically once it does.
- The MGE figures were tested on one complete *Klebsiella* genome only (distributions are degenerate).
- `--fix-us-georgia` is not exposed as a pipeline param (pneumococcal BV-BRC quirk); REPORT uses the default (off).
