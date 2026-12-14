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
| `R/performance.R` | Genotype vs lab: `genotype_lab_performance()`, `genotype_performance_plot()`, `genotype_performance_by_country()`, `country_heterogeneity()`, `genotype_performance_country_plot()`, `pbp_mic_pairs()`, `pbp_mic_agreement()`, `pbp_mic_plot()`. |
| `R/qc.R` | `plot_qc_overview()`: candidates per source × tier, QC fail reasons, completeness vs contamination, length/GC. |
| `R/amr.R` | `class_prevalence()`, `gene_prevalence()`, `count_classes()`, `multidrug_distribution()`, `plot_class_prevalence()`, `plot_gene_prevalence()`, `plot_multidrug()`. |
| `R/concordance.R` | `class_concordance_from_presence()`, `gene_concordance_from_hits()`, `plot_concordance()`. |
| `R/mge.R` | `plot_mge_overview()` (elements per genome, plasmid sizes, AMR genes by location), `complete_genomes()` (single-chromosome assemblies), `plot_replicon_tracks()`. |
| `R/mge_population.R` | All genomes: `mge_genome_flags()`, `amr_gene_locations()`, `plot_mge_genomes()` (carriage, carriage by lineage, AMR-gene locations). |
| `R/mge_clusters.R` | vclust clusters and length bins: `read_mge_clusters()`, `read_mge_cluster_summary()`, `read_mge_length_bins()`, `plot_mge_length_bins()`, `cluster_lineage_carriage()`, `plot_mge_clusters()`. |
| `R/calls.R` | `isolate_funnel()` (isolates per pipeline stage), `resistance_calls()` (lab call if known, else genotype prediction), `call_counts()`, `call_drugs()`, `lab_predicted_counts()`, `plot_lab_vs_predicted()`, `plot_isolates_resistance()`. |
| `R/lineage.R` | PopPUNK: `read_sample_lineages()`, `read_cluster_summary()`, `lineage_tables()`, `plot_lineages()`, `lineage_summary()`. |
| `R/composition.R` | Composition at one location through time: `composition_input()`, `busiest_location()`, `composition_assign()` (the grouping the dynamics panels share), `composition_over_time()`, `composition_levels()`, `composition_colours()` (PNWColors), `plot_composition_area()`. |
| `R/origins.R` | Putative origin of each determinant, i.e. the type of genetic change: `hit_origins()` (`mechanism` joined to geNomad's `location`), `origin_by_class()`, `plot_resistance_origins()`, `class_counts()` (drug-class burden per genome), `drug_origin_mix()` (per genome x antibiotic, pooling a genome's determinants for the class), `gain_event_origins()` (what kind of change each phyloAMR gain event was). |
| `R/tree.R` | Per-lineage trees: `locate_trees()`, `read_trees()`, `load_trees()` (medoid, BactDating and node dates), `tree_layout()` (rectangular phylogram, ape parser only; x can be node dates), `plot_lineage_tree()` (ladderized; tips coloured by resistance state, gain events marked, calendar axis with 95% credible intervals when dated, clade posterior support printed at each node), `tree_clusters()`, `plot_lineage_trees()` (one panel per large lineage), `tree_annotation()` / `tree_annotation_layout()` (the columns right of the tips: a susceptible/resistant square per antibiotic, the origin of the focal drug's resistance, and a drug-class burden bar). |
| `R/dynamics.R` | Resistance through time and ancestry: `read_phyloamr_clusters()`, `resistance_over_time()`, `plot_resistance_time()`, `muller_identities()`, `muller_tables()`, `muller_colours()`, `plot_muller()` (ggmuller), `plot_lineage_dynamics()`, `plot_ne_history()` (mlesky skygrid per lineage). |
| `R/recombination.R` | Gubbins 3.x: `locate_gubbins()`, `read_gubbins_stats()`, `read_gubbins_gff()`, `load_gubbins()`, `recombination_summary()`, `recombination_density()`, `plot_recombination()`. |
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
| `mge_replicons` | genomad_elements, amr_locations, qc_summary/metadata | Up to `--max-track-genomes` (6) single-chromosome assemblies (NCBI complete/chromosome, or one non-MGE contig), those with AMR genes on MGEs first: chromosome + proviruses + AMR genes; plasmid / virus contigs. Draft genomes cannot be drawn as tracks; `mge_genomes` covers every genome |
| `map_overview` | metadata (+ class presence) | Genomes, median year, % multidrug, % invasive per country |
| `map_classes_<tool>` | class presence, metadata | % genomes with each of the top classes per country |
| `map_phenotype` | phenotypes, metadata | % lab non-susceptible per antibiotic per country |
| `trend_by_country` | hits, phenotypes, metadata | % with marker per tool and % lab resistant per year bin, country × antibiotic, Wilson ribbons |
| `resistant_states` | hits, phenotypes, metadata | Genotype-state shares among lab-resistant isolates (sum to 1), country × antibiotic × tool |
| `genotype_performance` | genotype states, phenotypes | Sensitivity and specificity per antibiotic × source (AMRFinderPlus/AMRrules, RGI, CDC PBP contexts) against lab R/S |
| `pbp_mic_agreement` | spn_pbp_calls, bvbrc_amr_phenotypes | CDC PBP predicted vs laboratory MIC counts per antibiotic; within one doubling dilution highlighted |
| `mge_genomes` | genomad_elements / summary, amr_locations (+ lineages) | Every geNomad genome: A % with >= 1 plasmid / provirus / virus and with an AMR gene on an MGE; B the same per lineage (with PopPUNK); C share of each common AMR gene's copies by location |
| `mge_length_bins` | mge_clusters/mge_length_bins.tsv, mge_clusters.tsv | A element lengths per class (log axis, bin edges dashed); B % of elements with an AMRFinderPlus gene per length bin x class (Wilson 95%); C PTUs / vOTUs per bin, shared vs singleton |
| `mge_clusters` | mge_clusters/mge_cluster_summary.tsv, mge_clusters.tsv (+ lineages, genomad summary) | A up to `--top-mge-clusters` (25) clusters shared by >= 2 genomes, % of genomes (label: representative length, top AMR genes); B with PopPUNK lineages, % of each large lineage's genomes carrying each cluster |
| `isolates_resistance` | candidates, qc_summary, tool matrices, genomad, lineages, gubbins; genotype states, phenotypes | A isolates per pipeline stage (log axis when counts span > 20-fold); B per antibiotic, over the same isolates: lab call (R / I-NS / S / not reported) directly above each genotype source's prediction (R / S); % R inside, isolates on the right |
| `genotype_performance_country` | genotype states, phenotypes, metadata (country) | sensitivity, specificity and categorical agreement vs lab R/S per antibiotic x source x isolate country (Wilson 95%; All countries row; strip p = chi-squared test for differences between countries); tables `genotype_performance_by_country`, `genotype_performance_country_heterogeneity` |
| `lineages` | lineages/sample_lineages.tsv (+ calls, class presence) | Largest PopPUNK lineages: genomes; % R or I per antibiotic; % with each drug class |
| `composition_area` | lineages (or metadata mlst / serotype), metadata | Stacked area on [0, 1]: share of isolates per lineage and collection-year bin at one location (PNWColors; groups outside the top n as Other) |
| `resistance_origins` | amrfinder_hits.tsv (+ mge_amr/amr_locations.tsv) | Per drug class, the % of determinants that are point mutations vs acquired genes, the latter split by plasmid / prophage / no MGE detected |
| `lineage_trees` | phylo/<cluster>/*.medoid.nwk or *.dated.nwk (+ node_dates, node_support, phyloamr_traits) | The largest lineages' clonal genealogies, one panel each: tips by resistance state and gain event, clade posterior support printed at each node, with S/R columns for several antibiotics, an origin column and a drug-class burden bar beside the tips |
| `ne_history` | phylo/ne.tsv | Effective population size of each lineage through time (mlesky skygrid, log axis, bootstrap band) |
| `lineage_dynamics` | the above, plus calls and (with `run_phylo`) phylo/phyloamr_clusters.tsv | A composition_area; B % R or I per group and year bin (Wilson 95%, one shape per group) with an All isolates line; C one lineage's tree with each tip's resistance state and gain event (BactDating calendar axis with node credible intervals where dated); D Muller plot (ggmuller) nesting each phyloAMR phylogenetic cluster and the pooled singletons inside its lineage - phylo-subsampled genomes only |
| `recombination` | gubbins/<cluster>/*.per_branch_statistics.csv + *.recombination_predictions.gff (+ lineages/cluster_summary.tsv) | r/m per Gubbins cluster; recombination-block density along each cluster's reference-mapped alignment |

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
