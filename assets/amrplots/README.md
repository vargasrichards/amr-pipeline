# amrplots

Species-agnostic R plotting module for bacterial-amr-genomes. It reads the CONTRACT tables
(`docs/CONTRACT.md`) of a pipeline output directory and writes the report figures, tables and index. It
generalises the verified pneumococcal module `CARD/amrplots` (the original is unchanged).

Dependencies: R ≥ 4.4 with dplyr, tidyr, ggplot2, readr, stringr, purrr, tibble, scales (tidyverse), sf,
rnaturalearth, rnaturalearthdata, countrycode, patchwork, ggnewscale, ggh4x and ggrepel.

## Run

```bash
bin/make_report.R --outdir results --species "Streptococcus pneumoniae"     # writes results/report/
bin/make_report.R --help                                                    # all thresholds
```

```r
options(amrplots.dir = "assets/amrplots/R"); source("assets/amrplots/R/load.R")
d   <- load_outdir("results")                          # every CONTRACT table found (absent -> NULL)
p   <- plot_class_prevalence(class_prevalence(d$class_presence))
save_figure(p, "figs", "classes", 7.2, 3)
```

## Layout

| File | Contents |
|---|---|
| `R/load.R` | Checks dependencies and sources every module. |
| `R/style.R` | `theme_amr()`, colours (`SOURCE_COLOURS`, `MGE_COLOURS`, `TIER_COLOURS`), `save_figure()` (PNG 300 dpi + cairo PDF), `skip_figure()`, `combine_panels()`, `int_breaks()`. |
| `R/stats.R` | `wilson_ci()`, `prevalence_by()`, `cohen_kappa()`. |
| `R/metadata.R` | `clean_missing()`, optional `recode_us_georgia()`, `classify_site()`, `add_year_bins()`, `species_key()`. |
| `R/io.R` | `locate_tables()` (CONTRACT layout or flat staged files), typed readers, `load_outdir()`, `tool_universe()`. |
| `R/markers.R` | Genotype states from AMRrules / CARD / CDC PBP: `resolve_card_drugs()`, `card_targets()`, `amrrules_marker_rows()`, `rgi_marker_rows()`, `pbp_states()`, `genotype_states()`, `choose_drugs()`, `state_colours()`, `read_antibiotics()`. |
| `R/performance.R` | Genotype vs lab: `genotype_lab_performance()`, `genotype_performance_plot()`, `pbp_mic_pairs()`, `pbp_mic_agreement()`, `pbp_mic_plot()`. |
| `R/qc.R` | `plot_qc_overview()`: candidates per source × tier, QC fail reasons, completeness vs contamination, length/GC. |
| `R/amr.R` | `class_prevalence()`, `gene_prevalence()`, `count_classes()`, `multidrug_distribution()`, `plot_class_prevalence()`, `plot_gene_prevalence()`, `plot_multidrug()`. |
| `R/concordance.R` | `class_concordance_from_presence()`, `gene_concordance_from_hits()`, `plot_concordance()`. |
| `R/mge.R` | `plot_mge_overview()` (elements per genome, plasmid sizes, AMR genes by location), `plot_replicon_tracks()`. |
| `R/maps.R` | `world_geometry()`, `choropleth()`, `country_summary()`, `plot_map_overview()`, `plot_map_classes()`, `country_nonsusceptible()`, `plot_map_phenotype()`. |
| `R/compare.R` | `frequency_by_country_time()`, `plot_frequency_by_country()`, `resistant_state_shares()`, `plot_resistant_states()`, `resistant_marker_summary()`. |
| `R/report.R` | `run_report()`: builds every figure and table, `report_index.md`. |
| `antibiotics.tsv` | Antibiotic → display label → harmonised drug class(es) (`;`-separated, most specific class). |

Every figure function returns a ggplot/patchwork, or `NULL` after a `skip <figure>: <reason>` message when its
inputs are absent or too small. `run_report()` records skipped figures in `report_index.md`.

## Figures (`report/figures/<name>.png|.pdf`)

| Name | Inputs | Content |
|---|---|---|
| `qc_overview` | candidates, qc_summary | A candidates per source × tier; B QC fail reasons; C completeness vs contamination; D length and GC |
| `amr_classes` | `*_class_presence` | A class prevalence per tool (Wilson 95%); B genomes by number of classes |
| `amr_genes` | `*_presence` | Top genes per tool (Wilson 95%) |
| `concordance` | compare/ or both tools' matrices/hits | A class call composition; B Cohen's kappa; C genes with most discordant calls |
| `mge_overview` | genomad_elements (+ summary), amr_locations | A elements per genome; B plasmid sizes; C AMR genes by class × location |
| `mge_replicons` | genomad_elements, amr_locations, qc_summary/metadata | Chromosome + proviruses + AMR genes; plasmid / virus contigs, complete genomes only |
| `map_overview` | metadata (+ class presence) | Genomes, median year, % multidrug, % invasive per country |
| `map_classes_<tool>` | class presence, metadata | % genomes with each of the top classes per country |
| `map_phenotype` | phenotypes, metadata | % lab non-susceptible per antibiotic per country |
| `trend_by_country` | hits, phenotypes, metadata | % with marker per tool and % lab resistant per year bin, country × antibiotic, Wilson ribbons |
| `resistant_states` | hits, phenotypes, metadata | Genotype-state shares among lab-resistant isolates (sum to 1), country × antibiotic × tool |
| `genotype_performance` | genotype states, phenotypes | Sensitivity and specificity per antibiotic × source (AMRFinderPlus/AMRrules, RGI, CDC PBP contexts) against lab R/S |
| `pbp_mic_agreement` | spn_pbp_calls, bvbrc_amr_phenotypes | CDC PBP predicted vs laboratory MIC counts per antibiotic; within one doubling dilution highlighted |

## Definitions and caveats

- **Genotype states** (`R/markers.R`, `docs/MARKERS.md`). AMRFinderPlus: AMRrules markers (`amrrules_markers.tsv`:
  expert-rule I/R, or no rule and AMRFinderPlus core scope). RGI: CARD drug classes of passing hits. *S. pneumoniae*
  beta-lactams: the CDC PBP predictor's own S/I/R call, one source per breakpoint context. Lab antibiotics are matched
  to CARD drugs (`card_drugs.tsv`, `antibiotic_aliases.tsv`); a marker row applies when it names that drug or a CARD
  class the drug belongs to. The state is the genome's most prevalent marker among the top `--top-k-states`, else
  "Other gene", else "No marker". Without AMRrules/CARD tables the older harmonised `drug_class` matching is used.
- **Genotype vs lab performance** (`R/performance.R`): sensitivity/specificity/PPV/NPV per source x antibiotic
  against lab Resistant/Susceptible (I/NS counted, not reclassified); CDC PBP MIC essential agreement (±1 dilution).
- **Multidrug** = ≥ 3 classes after merging carbapenem/cephalosporin into beta-lactam and macrolide,
  lincosamide, streptogramin into one (MLS); `other` and `efflux-multidrug` are not counted.
- **Lab resistance** = phenotype `Resistant`; conflicting calls are dropped. Maps' non-susceptible also counts
  Intermediate and Nonsusceptible.
- **Chromosome length** in `mge_replicons` = assembly length minus whole-contig elements (geNomad does not
  report the length of non-MGE contigs); without qc_summary the largest observed coordinate is used.
- **Country cleaner.** `--fix-us-georgia true` recodes BV-BRC "Georgia" that means the US state (BioProject
  PRJEB3084 or geo_loc_name USA) to USA. It is off by default.
