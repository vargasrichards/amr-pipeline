# bacterial-amr-genomes: interface contract (v1)

This file fixes, for every stage, the output directory layout, the exact TSV schemas, the parameters and the
quality tiers. Every module, collation script and plotting function reads and writes exactly these files.
Change a schema here first, then in the code.

## General conventions
- **Tables:** tab-separated, UTF-8, one header row, `\n` line ends.
- **Missing values:** empty string. Never write `NA`, `None` or `-`.
- **Booleans:** `true` / `false`.
- **Sample key:** `sample` is the requested assembly accession (`GCA_…`/`GCF_…` with version). Every
  per-genome table is keyed on `sample`.
- **Lists inside a cell** are separated by `;` with no spaces.
- **Coordinates** are 1-based and inclusive. `contig` is the FASTA header up to the first whitespace.
- **Species key:** `species_key` = species name with every non-alphanumeric run replaced by `_`
  (`speciesKey()` in main.nf, `species_key()` in qc_summary.py).
- **Presence matrices** contain one row for every QC-pass genome, including genomes with no hits.
  Values are 0/1.
- **Drug classes** use the harmonised labels in `assets/drug_class_map.tsv`, lower case:
  `aminoglycoside, beta-lactam, carbapenem, cephalosporin, colistin, fosfomycin, fusidic-acid, glycopeptide,
  lincosamide, macrolide, mupirocin, nitrofuran, oxazolidinone, phenicol, pleuromutilin, quinolone, rifamycin,
  streptogramin, streptothricin, sulfonamide, tetracycline, trimethoprim, efflux-multidrug, other`.
  `carbapenem` and `cephalosporin` are subclasses that are *also* tagged `beta-lactam`.

## Directory layout (`params.outdir`)
```
discover/   candidates.tsv  discover_summary.txt  ncbi_reports.tsv  bvbrc_genomes.tsv
fetch/      resolution.tsv  genome_manifest.tsv  fetch_summary.txt  download_failures.tsv
metadata/   metadata.tsv  bvbrc_amr_phenotypes.tsv  phenotypes_collapsed.tsv  biosample_attributes.tsv
qc/         qc_summary.tsv  qc_pass.tsv  qc_report.txt  species_summary.tsv
amrfinder/  raw/amrfinder_<species_key>_b<NNNNN>.tar  amrfinder_hits.tsv  amrfinder_presence.tsv
            amrfinder_class_presence.tsv  amrfinder_genome_summary.tsv  organism_used.tsv  amrfinder_version.txt
rgi/        raw/rgi_<species_key>_b<NNNNN>.tar  rgi_hits.tsv  rgi_presence.tsv  rgi_class_presence.tsv
            rgi_genome_summary.tsv  rgi_filter_report.txt  rgi_version.txt
genomad/    raw/genomad_<species_key>_b<NNNNN>.tar  genomad_elements.tsv  genomad_genome_summary.tsv  genomad_version.txt
mge_amr/    amr_locations.tsv
compare/    gene_concordance.tsv  class_concordance.tsv  discordant_calls.tsv
amrrules/   amrrules_interpreted.tsv  amrrules_genome_summary.tsv  amrrules_markers.tsv  amrrules_coverage.tsv
            card_drugs.tsv  amrrules_version.txt
spn_pbp/    raw/spn_pbp_<species_key>_b<NNNNN>.tar  spn_pbp_predictions.tsv  spn_pbp_calls.tsv  spn_pbp_version.txt
report/     figures/*.png + *.pdf  tables/*.tsv  report_index.md
pipeline_info/
```
**Raw per-genome outputs are batch archives.** Each annotation task (`annot_batch_size` genomes) writes one
uncompressed tar instead of one file, or one folder of files, per genome: `<tool>_<species_key>_b<NNNNN>.tar`
(`NNNNN` = 0-based batch number within the species). The members keep the old per-genome names and layout:
`<sample>.amrfinder.tsv` (header only = no hits), `<sample>.rgi.txt.gz`, `<sample>.pbp.json` and
`<sample>/<sample>_summary/…` for geNomad (`.fna`/`.faa` gzipped, plus `<sample>_contigs.tsv`). A batch in which no
genome produced a result is an empty tar. The collation scripts read the members in place (`bin/amrlib.py`), so no
per-genome file is ever unpacked, in `work/` or in `outdir`. Read one with e.g.
`tar -xOf amrfinder/raw/amrfinder_Streptococcus_pneumoniae_b00003.tar GCA_000006885.1.amrfinder.tsv`, list one with
`tar -tf`. `publish_raw: false` publishes only the collated tables. For N genomes the annotation outputs are about
4 × N / `annot_batch_size` files, instead of about 13 × N (geNomad alone wrote 10 files and 2 folders per genome).

(funcscan/, poppunk/, lineages/ and gubbins/ keep their current layout; they are optional. REPORT reads
`lineages/sample_lineages.tsv` (`sample, species, poppunk_cluster, external_scheme, external_cluster, mode, cluster`),
`lineages/cluster_summary.tsv` and, per Gubbins cluster, `gubbins/<cluster>/<cluster>.per_branch_statistics.csv`
(tab-separated, Gubbins 3.x columns) and `<cluster>.recombination_predictions.gff`; with `run_gubbins` REPORT waits for
every Gubbins job.)

With `run_pangwes`, `pangwes/<species_key>/` holds one PAN-GWES run per species (`STEM` = `<species_key>_k<pangwes_k>`):
`STEM.samples.tsv`, `STEM.sample_weights.tsv` (PopPUNK weights only), `STEM.*.spydrpick_couplings.1-based.*edges`
(SpydrPick format: `pos1 pos2 genome_distance aracne mi`, 1-based, no header), `STEM.ud_0_based` (unitig_distance
format: `unitig1 unitig2 mean_distance aracne mi count sample_variance min_distance max_distance median_distance`,
0-based, no header, `-1` = undefined), `STEM_gwes_{mean,median}_distance.png`, `STEM.gwes_pairs.tsv` and, with
`pangwes_keep_gfa`, `STEM.gfa1`. The two upstream formats are kept unchanged so the upstream plotting scripts work on them.

## Schemas

### discover/candidates.tsv: one row per unique assembly (GCA/GCF pair collapsed)
| column | meaning |
|---|---|
| accession | Preferred accession: GCF if a live paired GCF exists, otherwise GCA; for an AllTheBacteria assembly its BioSample (`SAMN…`, `SAMEA…`, `SAMD…`). This becomes `sample`. |
| paired_accession | The other member of the GCA/GCF pair, or empty. |
| sources | Where the assembly was found: `ncbi`, `bvbrc`, `ncbi;bvbrc`, or `atb` (AllTheBacteria, `sources` with atb). |
| organism | NCBI organism name (BV-BRC genome_name if the assembly is BV-BRC only). |
| species | Binomial name derived from `organism`. |
| taxid | NCBI taxon id. |
| strain | Strain name. |
| biosample | NCBI BioSample (BV-BRC `biosample_accession` as fallback); the isolate key used for deduplication. |
| assembly_level | `Complete Genome`, `Chromosome`, `Scaffold` or `Contig`. |
| assembly_status | NCBI status (`current` or `suppressed`); empty for an AllTheBacteria assembly. |
| release_date | Release date as YYYY-MM-DD. |
| collection_year | Year the isolate was collected (BioSample collection_date, else BV-BRC), '' when unknown. Drives the `oldest_frac` reservation. |
| n_contigs | Number of contigs. |
| contig_n50 | Contig N50 in bp. |
| genome_length | Genome length in bp. |
| gc_percent | GC content (%). |
| checkm_completeness | Reported CheckM completeness (%): NCBI value, else BV-BRC value. |
| checkm_contamination | Reported CheckM contamination (%), same order of preference. |
| checkm_source | `ncbi`, `bvbrc`, `atb` (AllTheBacteria CheckM2) or empty. |
| ani_status | NCBI ANI taxonomy check: `OK`, `Inconclusive`, `Failed` or empty. |
| atypical | `true` if NCBI flags the assembly as atypical (with the warnings joined by `;` in `atypical_reasons`). |
| atypical_reasons | NCBI atypical warnings, `;`-separated. |
| is_mag | `true` if the assembly is derived from a metagenome or environmental sample. |
| bvbrc_genome_id | BV-BRC genome id. |
| bvbrc_genome_quality | BV-BRC genome_quality (`Good` or `Poor`). |
| tier | `high`, `medium_high`, `low`, `excluded` or `unassessed` (rules below). |
| tier_reason | `;`-separated rule labels explaining the tier. |
| selected | `true` if the assembly goes to download, given `assembly_levels`, `min_tier`, `include_unassessed` and `max_genomes`. |
| duplicate_of | Empty for the one assembly kept per BioSample; otherwise the accession that was kept. Duplicates are never selected and carry `duplicate_biosample` in `tier_reason`. |
| bioproject | BioProject of the assembly record (NCBI `assembly_info.bioproject_accession`, else BV-BRC). PRJNA514245 for every NCBI Pathogen Detection re-assembly. |
| sample_project | BioProject of the study that collected the isolate (rules in "Sample projects"); `owner:<BioSample owner>` when only the owner is known; empty when nothing is known. |
| sample_project_source | `biosample`, `assembly`, `run_study`, `owner` or `none`. |
| project_weight | Selected assemblies only: (selected / projects) / selected in the same project (mean 1). Weighting by it counts every sample project equally; empty when not selected. |

### fetch/: unchanged
`resolution.tsv` and `genome_manifest.tsv` keep the columns written by `bin/fetch_genomes.py` and
`merge_fetch.py`. The manifest's `fna_path` points to `<genome_store>/<requested>.fna.gz`.
With AllTheBacteria, `atb_manifest.tsv` (same columns; `resolution` and `source` = `atb`) and
`atb_download_summary.txt` are written next to them; QC and annotation read the two manifests together.

### metadata/
- **metadata.tsv**: `META_COLS` of `fetch_genomes.py` (keyed on `requested`; this equals `sample`).
- **phenotypes_collapsed.tsv**: `sample, antibiotic, phenotype, n_records`. Only laboratory-method rows are used.
  `phenotype` is `Resistant`, `Intermediate`, `Susceptible`, `Nonsusceptible` or `conflict`.

### qc/qc_summary.tsv: one row per downloaded genome
`sample, species, species_key, tier, checkm_source, completeness, contamination, n_contigs, n50, length, gc,
n_fraction, length_ratio, gc_delta, skani_ani, skani_af, skani_ref, ani_status, qc_status, fail_reasons`

- `checkm_source` is `reported`, `checkm2` or `none`.
- `length_ratio` = length / species median.
- `gc_delta` = GC − species median GC, in percentage points.
- `qc_status` is `pass` or `fail`.
- `fail_reasons` uses `;`-separated labels from this set: `completeness`, `contamination`, `contigs`, `n50`,
  `length`, `gc`, `n_fraction`, `skani_species`, `ani_failed`, `atypical`, `species_filter`, `no_checkm`.

`qc_pass.tsv` has the columns `sample, species, species_key` (unchanged).

### Standardised AMR hits: amrfinder/amrfinder_hits.tsv and rgi/rgi_hits.tsv
These are long tables, one row per hit. Both tools use the same columns:
`sample, tool, gene, gene_key, drug_class, tool_class, mechanism, scope, contig, start, end, strand, identity,
coverage, evidence, passes_filter, filter_reason`

- `tool` is `AMRFinderPlus` or `RGI`.
- `gene` is the tool's own name (`erm(B)`, `ErmB`, `pbp2x_T338A`, …).
- `gene_key` = `gene` in lower case with all non-alphanumerics removed, and with point-mutation suffixes
  removed (`parC_S79F` → `parc`). `assets/gene_aliases.tsv` maps tool-specific names to a shared key
  (`mef(E)` ↔ `mef(A)`).
- `drug_class` is the `;`-separated list of harmonised drug classes.
- `tool_class` is the tool's raw class string.
- `mechanism` is `gene`, `point` (AMRFinderPlus POINT, RGI protein variant model) or `rrna` (RGI rRNA model).
- `scope`:
  - `core`, `plus` (AMRFinderPlus plus) or `intrinsic`. An AMRFinderPlus hit of a species with an AMRrules
    ruleset is `intrinsic` when every AMRrules rule it matches says gene context `core` and phenotype
    `wildtype` (amrrules/, docs/MARKERS.md); otherwise (other species, and all RGI hits) a hit is `intrinsic`
    when it matches `assets/intrinsic_genes.tsv` for that species.
- `identity` and `coverage` are percentages. For RGI, `coverage` = Percentage Length of Reference Sequence.
- `evidence`: AMRFinderPlus `Method`, or RGI `Cut_Off` (`Perfect` / `Strict` / `Loose`).
- `passes_filter` is `true` for hits that go into presence matrices and plots. `filter_reason` says why a hit
  failed: `loose`, `identity`, `coverage`, `variant_other_genus`, `intrinsic`, `plus_scope`, `partial_method`
  or `not_amr_type`.

### Presence matrices
- **`*_presence.tsv`**: `sample` plus one column per `gene` (the tool's own name, so point mutations stay
  separate). Only hits with `passes_filter == true` count.
- **`*_class_presence.tsv`**: `sample` plus one column per harmonised drug class.

### Per-genome summaries: `*_genome_summary.tsv`
`sample, n_hits, n_genes, n_classes, classes, genes, multidrug_3plus`

`multidrug_3plus` is `true` when there are ≥3 classes, counting macrolide, lincosamide and streptogramin as one.
For a species with an AMRrules ruleset, AMRFinderPlus calls that every matched rule puts in clinical category S
are left out of this count (`classes` and `n_classes` still list them); the flag is then a count of classes the
genome is predicted **resistant** to, not of classes a gene was found for (docs/MARKERS.md).

### genomad/genomad_elements.tsv: one row per element
`sample, element_id, contig, element_class, topology, start, end, length, score, fdr, n_genes, n_hallmarks,
marker_enrichment, conjugation_genes, amr_genes, taxonomy, replicon`

- `element_class` is `plasmid`, `provirus` or `virus`.
- For whole-contig elements, `start` = 1 and `end` = contig length.
- `replicon` is the replicon label taken from the FASTA header, if present.

### genomad/genomad_genome_summary.tsv
`sample, n_plasmid, n_provirus, n_virus, plasmid_bp, provirus_bp, virus_bp, n_conjugative_plasmids, status`

`status` is `ok` or `failed`.

### mge_amr/amr_locations.tsv: one row per passing AMRFinderPlus hit (RGI optional, tagged in `tool`)
`sample, tool, gene, gene_key, drug_class, contig, start, end, location, element_id`

- `location` is `chromosome`, `plasmid`, `provirus` or `virus`.
- A hit on a contig that geNomad did not call is `chromosome` (meaning: not on a detected MGE).
- A hit overlapping a provirus interval is `provirus`.

### mge_clusters/ (run_mge_clusters; vclust clusters and length bins of geNomad elements)
Elements are clustered in two groups: **plasmid** (plasmid taxonomic units `PTU_<n>`, IMG/PR settings: ANI ≥ 70%,
coverage ≥ 50%, Leiden on gANI ≥ 0.35, resolution 0.9) and **virus** (viruses and proviruses together, vOTUs
`vOTU_<n>`, MIUViG: ANI ≥ 95%, coverage ≥ 85%, Leiden). Thresholds: `mge_plasmid_*`, `mge_virus_*`. Clusters are
numbered by decreasing genome prevalence. Before clustering, identical sequences (either strand; `vclust
deduplicate`) are collapsed and each copy then gets its retained sequence's cluster. The prefilter keeps the
`mge_vclust_max_seqs` (200) best matches per sequence over `mge_vclust_kmers_fraction` (0.2) of the k-mers.
With `mge_cluster_mode = 'kmer'` the alignment step is skipped and clusters are built from the prefilter's Kmer-db
identities (ANI ≈ k-mer identity over the shorter sequence, coverage ≈ length ratio): faster but approximate. Elements shorter than `mge_cluster_min_length` (1 kb) are not clustered
but are counted in the length bins. Length bins come from `mge_length_bins` (breakpoints in bp; labels such as
`<5 kb`, `5-10 kb`, `>=200 kb`). AMR genes are AMRFinderPlus rows of `mge_amr/amr_locations.tsv` on the element.
`vclust/<group>_clusters.tsv` and `<group>_vclust_version.txt` keep vclust's own output and settings.
- **mge_clusters.tsv**: `sample, element_id, element_class, group, length, length_bin, cluster, representative,
  cluster_size, cluster_genomes, conjugative, amr_genes`. One row per geNomad element. `representative` =
  `<sample>|<element_id>` of the cluster's representative (vclust: the longest sequence); `cluster` and the cluster
  columns are empty for unclustered elements. `conjugative` uses the rule of `n_conjugative_plasmids`.
  `amr_genes` is `;`-separated.
- **mge_cluster_summary.tsv**: `cluster, group, n_elements, n_genomes, pct_genomes, representative,
  representative_length, length_bin, median_length, min_length, max_length, element_classes, n_elements_amr,
  pct_elements_amr, amr_genes, n_conjugative`. `pct_genomes` is over genomes with geNomad status `ok`;
  `length_bin` is the representative's; `element_classes` = `class:count;...`; `amr_genes` = `gene:elements;...`
  (top 10).
- **mge_length_bins.tsv**: `element_class, length_bin, bin_min, bin_max, n_elements, n_genomes, pct_genomes,
  median_length, n_clusters, n_singleton_clusters, n_elements_amr, pct_elements_amr, top_amr_genes, n_conjugative`.
  One row per class × bin (zero rows included). `bin_max` is empty for the last bin. `n_clusters` counts clusters
  with an element in the bin, and is empty when the class's group was not clustered. `n_conjugative` is for
  plasmids only.

### compare/
- **class_concordance.tsv**: `drug_class, n_both, n_rgi_only, n_amrfinder_only, n_neither, n_genomes,
  agreement_pct, kappa`
- **gene_concordance.tsv**: `gene_key, rgi_names, amrfinder_names, n_both, n_rgi_only, n_amrfinder_only,
  n_neither, kappa`
- **discordant_calls.tsv**: `sample, gene_key, called_by, rgi_name, amrfinder_name, contig, start, end`

### amrrules/ (run_amrrules; docs/MARKERS.md)
- **amrrules_interpreted.tsv**, **amrrules_genome_summary.tsv**: the AMRrules engine's own outputs, unchanged
  (AMRrules conventions: `-` = none).
- **amrrules_markers.tsv**: `sample, drug, drug_class, marker, basis, amrfinder_scope, clinical_category,
  phenotype, evidence_grade, rule_ids, combo_rules, organism`. Long form of the genome summary: one row per
  sample x CARD drug (`(all)` = class-level row) x marker. `basis` is `rule non-S`, `no rule` or `rule S`;
  `amrfinder_scope` is the AMRFinderPlus Scope of the call (`core` / `plus`).
- **amrrules_coverage.tsv**: `species, amrrules_organism, ruleset, n_rules, n_genomes` (`ruleset` = `none` when
  AMRrules has no rules for the species: drug mapping only).
- **card_drugs.tsv**: `drug, aro, drug_class, ancestors, synonyms, components` (CARD ontology used by AMRrules;
  `ancestors` = all is_a ancestors, `components` = has_part of mixtures).
- **amrrules_version.txt**: `item, version, url, sha256` of the AMRrules release, RefGene hierarchy and CARD files.

### spn_pbp/ (run_spn_pbp; S. pneumoniae only; docs/MARKERS.md)
- **spn_pbp_predictions.tsv**: `sample, status, message`, then every field of the CDC predictor JSON verbatim
  (`pbp1a, pbp2b, pbp2x, penMic, penMeningitis, penNonMeningitis, amxMic, amx, memMic, mem, ctxMic,
  ctxMeningitis, ctxNonMeningitis, croMic, croMeningitis, croNonMeningitis, cxmMic, cxm`; `NF` = PBP not found).
- **spn_pbp_calls.tsv**: `sample, antibiotic, mic, context, category` (long form; `context` = `meningitis`,
  `non-meningitis` or `single`; MIC strings and S/I/R categories as the predictor reports them).
- **spn_pbp_version.txt**: predictor release tag, URL and sha256.

### pangwes/ (run_pangwes; PAN-GWES, one directory per species)
- **STEM.samples.tsv**: `sgg_index, reference_index, sample, record`. `sgg_index` is the 0-based row of the SpydrPick
  pseudo-alignment and of the genome graph (SGG) list; `reference_index` is gfa_parser's 1-based reference number;
  `record` is the pseudo-alignment record name after the index.
- **STEM.sample_weights.tsv**: `sample, lineage, lineage_size, weight` (pseudo-alignment order). `lineage` is the
  `cluster` of `lineages/sample_lineages.tsv`, empty if the sample has none (then `lineage_size` = 1);
  `weight` = 1 / `lineage_size`.
- **STEM.gwes_pairs.tsv**: `species, unitig1, unitig2, mi, aracne, connected_sgg, connected_frac, mean_distance,
  median_distance, min_distance, max_distance, rsd, beyond_ld, unitig1_seq, unitig2_seq`. Pairs whose distance is
  defined, connected in ≥ `pangwes_min_sgg_frac` of the genome graphs and with `rsd` (SD / mean distance) ≤
  `pangwes_rsd_max`; the top `pangwes_max_pairs` by `mi`, sorted by `mi` descending. Unitig ids are 0-based rows of
  gfa_parser's `.unitigs`. Distances are graph distances in bp; `median_distance` is empty with
  `pangwes_median = false`. `aracne` = SpydrPick's ARACNE flag (`true` = kept as a direct coupling). `beyond_ld` =
  distance (median when computed, else mean) ≥ `pangwes_ld_distance`.

## Quality tiers (applied in discover/ from reported metrics, re-checked in qc/ after download)
1. `excluded` when any of these holds: `atypical == true` (unless `allow_atypical`), `is_mag == true`,
   `ani_status == Failed`, or species ≠ target species.
2. `high` when not excluded and either `assembly_level` ∈ {Complete Genome, Chromosome} (unless a reported
   CheckM has completeness < `min_completeness` or contamination > `max_contamination`: then `low`, reasons
   `complete_level;completeness|contamination`), or (completeness ≥ `high_min_completeness` (95), contamination ≤
   `high_max_contamination` (2) and contigs ≤ `high_max_contigs` (200)).
3. `medium_high` when completeness ≥ `min_completeness` (90), contamination ≤ `max_contamination` (5),
   contigs ≤ `max_contigs` (500) and N50 ≥ `min_n50` (20000).
4. `unassessed` when no CheckM values are reported and the assembly is not excluded. These are downloaded only
   if `include_unassessed`, and CheckM2 then decides.
5. `low` otherwise.

`min_tier` (`high` | `medium_high`, default `medium_high`) selects for download.
`assembly_levels` (default `complete,chromosome`) restricts the download to whole, closed genomes: assemblies at
another level (`scaffold`, `contig`, or no reported level) stay in `candidates.tsv` with their tier but are not
selected (`discover_summary.txt`, "not selected": `level_scaffold`, `level_contig`, `level_unknown`). Use
`complete` for Complete Genome only, add `scaffold`/`contig` for drafts, or `all` for the previous behaviour. Within
a BioSample, an assembly at an allowed level is always chosen as the representative over a draft that would be
filtered out.
`max_genomes` (default 0 = no cap) takes a seeded random sample (`sample_seed`) stratified by tier, so test runs
stay reproducible.

## New and changed params (main.nf / nextflow.config)
```
species              = null      // e.g. 'Streptococcus pneumoniae' (or taxon = NCBI taxid); replaces accessions
taxon                = null
sources              = 'ncbi,bvbrc'   // + atb: AllTheBacteria (section "AllTheBacteria")
assembly_levels      = 'complete,chromosome'   // v1.6: whole, closed genomes by default
publish_raw          = true      // v1.6: per-batch archives of raw tool outputs (<tool>/raw/*.tar)
min_tier             = 'medium_high'
include_unassessed   = true
allow_atypical       = false
max_genomes          = 0
sample_seed          = 42
accessions           = null      // still supported: skips discover, tiers computed from metadata
high_min_completeness = 95;  high_max_contamination = 2;  high_max_contigs = 200
min_completeness = 90;  max_contamination = 5;  max_contigs = 500;  min_n50 = 20000
checkm2_mode         = 'missing' // missing | all | none
skani_reference      = 'auto'    // FASTA of the species type/reference genome for the skani species check;
                                 // auto = bundled reference (S. pneumoniae; other species: no check) | 'none' = off
skani_min_ani        = 95;  skani_min_af = 50
length_tolerance     = 0.25;  gc_tolerance = 1.5;  max_n_fraction = 0.05
annot_batch_size     = 50
run_amrfinder = true;  amrfinder_db = null;  amrfinder_plus = true
run_rgi = true;  card_db = null (card.json or CARD tarball);  card_version = '4.0.2'
rgi_low_quality = true;  rgi_include_loose = false;  rgi_include_nudge = false
rgi_min_identity = 90;  rgi_min_coverage = 80;  rgi_variant_genus = 'auto'   // auto = genus of params.species
run_genomad = true;  genomad_db = null;  genomad_splits = 8;  genomad_mode = ''   // '' | --conservative | --relaxed
run_amrrules = true;  amrrules_version = 'v1.0.1';  amrrules_card_version = '4.0.1';  amrrules_store
run_spn_pbp = true;  spn_pbp_version = '20260916';  spn_pbp_store
run_report = true;  report_min_n = 10;  report_bin_years = 5
run_funcscan = false;  run_poppunk = false;  run_gubbins = false
run_mge_clusters = true;  mge_cluster_min_length = 1000;  mge_length_bins = '5000,10000,20000,50000,100000,200000'
mge_plasmid_min_kmers = 20;  mge_plasmid_min_ident = 0.5;  mge_plasmid_ani = 0.70;  mge_plasmid_qcov = 0.50
mge_plasmid_gani = 0.35;  mge_plasmid_resolution = 0.9;  mge_virus_ani = 0.95;  mge_virus_qcov = 0.85
mge_cluster_mode = 'align';  mge_vclust_max_seqs = 200;  mge_vclust_kmers_fraction = 0.2;  mge_vclust_batch_size = 0
run_pangwes = false;  pangwes_version = '1.0.0';  pangwes_store;  pangwes_min_genomes = 50;  pangwes_k = 61
pangwes_keep_gfa = false;  pangwes_weights = 'auto'   // auto | poppunk | spydrpick | none
pangwes_maf = 0.05;  pangwes_mi_values = 50000000;  pangwes_spydrpick_args = '';  pangwes_median = true
pangwes_min_sgg_frac = 0.05;  pangwes_rsd_max = 1;  pangwes_ld_distance = 20000;  pangwes_max_pairs = 100000
```

## Track ownership
Each track edits only the files it owns and records its process interface in `docs/tracks/<track>.md`.

| Track | Owns |
|---|---|
| Retrieval QC | `bin/discover_assemblies.py`, `bin/qc_summary.py`, `bin/fetch_genomes.py` (minimal edits), `modules/discover.nf`, `modules/fetch.nf`, `modules/qc.nf`, `tests/retrieval/`, `docs/tracks/retrieval_qc.md` |
| Annotation | `modules/amrfinder.nf`, `modules/rgi.nf`, `modules/genomad.nf`, `modules/collate.nf`, `bin/collate_amrfinder.py`, `bin/collate_rgi.py`, `bin/collate_genomad.py`, `bin/amr_locations.py`, `bin/compare_tools.py`, `bin/amrlib.py`, `modules/amrrules.nf`, `modules/spn_pbp.nf`, `bin/provision_amrrules.py`, `bin/run_amrrules.py`, `bin/provision_spn_pbp.py`, `bin/run_spn_pbp.sh`, `bin/collate_spn_pbp.py`, `assets/drug_class_map.tsv`, `assets/gene_aliases.tsv`, `assets/intrinsic_genes.tsv`, `tests/annotation/`, `docs/tracks/annotation.md` |
| PAN-GWES | `modules/pangwes.nf`, `bin/pangwes_samples.py`, `bin/pangwes_pairs.py`, `tests/retrieval/test_pangwes.py`, `docs/tracks/pangwes.md` |
| Plotting | `assets/amrplots/**`, `bin/make_report.R`, `modules/report.nf`, `docs/MARKERS.md`, `tests/plotting/`, `docs/tracks/plotting.md` |
| Integration | `main.nf`, `nextflow.config`, `conf/*.config`, `README.md`, `run_pipeline.sbatch`, `params.hpc.yaml` |

Each `docs/tracks/<track>.md` lists the process names, their `input:` and `output:` declarations (with emit
names), the params read, the software (conda spec and container), the expected resources, and the test
commands with their observed output.

## v1.1 clarifications (adopted during implementation)
- **Selection:**
  - Assemblies that are not `current` at NCBI are not selected unless `--include-suppressed` is given.
    Their `tier_reason` contains `not_live_at_ncbi`.
  - `max_genomes` gives every non-empty eligible tier 1 slot, then splits the rest in proportion to tier size.
- **Defaults:** `include_unassessed = false` and `metadata_sources = ncbi,bvbrc,bvbrc_amr`.
- **New param:** `allow_missing_checkm` (default false). Together with `checkm2_mode = none` it gives the fastest QC
  (no CheckM requirement).
- **Hit filtering:**
  - `filter_reason` holds the first failing rule only.
  - AMRFinderPlus `tool_class` = `Class|Subclass`.
  - `PARTIAL_CONTIG_END` hits pass; `PARTIAL` and `INTERNAL_STOP` hits do not.
- **Multidrug and class tables:** `multidrug_3plus` counts groups: MLS = 1, beta-lactam/carbapenem/cephalosporin = 1,
  efflux-multidrug is not counted, and for AMRFinderPlus calls in a species with an AMRrules ruleset, rule-S calls
  are not counted either. `*_class_presence.tsv` always lists all 24 classes.
- **Tool status tables:** each tool also writes `<tool>_status.tsv` (`sample, status, message`) inside its task. Genomes
  whose run failed appear in presence matrices as all-zero rows; check the status tables before reading those zeros
  as absences.
- **geNomad summaries:** each geNomad summary directory also contains `<sample>_contigs.tsv`
  (`contig, length, description`).

## v1.2: one assembly per isolate (BioSample deduplication)
Different assemblies of one isolate share a BioSample but not a GCA/GCF pair. A common case is NCBI Pathogen
Detection's SKESA re-assembly (PRJNA514245) of reads that another submitter had already assembled. GCA/GCF pair
collapsing does not remove these, so discovery keeps exactly one assembly per BioSample.

**Representative**, chosen by `representative_key()` in `bin/discover_assemblies.py`, in this order (an assembly
at a level in `assembly_levels` always comes first):
1. best tier;
2. current at NCBI;
3. RefSeq (GCF);
4. assembly level (complete first);
5. CheckM completeness − 5 × contamination;
6. larger contig N50;
7. fewer contigs;
8. accession.

**candidates.tsv:** gains `biosample` (after `strain`) and `duplicate_of` (last column).

**discover_summary.txt:** reports `biosamples_with_duplicates`, `assemblies_marked_duplicate` and `unique_isolates`.

**S. pneumoniae (December 2026):**
- 266 BioSamples had 2 assemblies, so 266 assemblies were marked as duplicates and 87,122 isolates remain.
- 108 of the dropped assemblies were Pathogen Detection re-assemblies.
- The default selection fell from 18,981 to 18,916 assemblies, one per isolate.

## v1.3: sample projects (partial correction of sampling bias)
Public collections are dominated by a few studies. For S. pneumoniae in December 2026, two surveillance
BioProjects (PRJNA284954 and PRJNA1034002, ~14k isolates each) hold 32 % of the isolates eligible with
`include_unassessed: true`. Discovery therefore records the study behind each isolate and can limit its weight.

**sample_project**, first match wins (all from the dataset report discovery already downloads, except `run_study`):
1. `biosample`: a BioProject linked to the BioSample (`biosample.bioprojects`). With several, the one shared by most
   candidates (the umbrella study).
2. `assembly`: the assembly's own BioProject, unless it is listed in `assembly_only_projects` (default PRJNA514245,
   NCBI Pathogen Detection, which re-assembles other studies' reads).
3. `run_study`: with `resolve_run_studies: true`, the ENA study of the BioSample's sequencing runs (ENA portal API,
   `result=read_run`, 100 BioSamples per POST, ≤ 1 request/s). Only queried for eligible assemblies still without a
   project, mostly Pathogen Detection re-assemblies of EBI BioSamples, whose NCBI copy has no project link.
   `discover/run_studies.tsv` (`biosample`, `study_accessions`) records the answers.
   S. pneumoniae: 14,227 lookups with `include_unassessed: true` (~25 min at ~9 s per 100), 0 without.
4. `owner`: `owner:<BioSample owner>`, e.g. `owner:EBI`.
5. `none`: empty. Such assemblies count as their own one-genome project.

**Selection** (after tier, BioSample and status eligibility):
- `project_max_genomes` (default 0 = off): at most N selected per sample project, a seeded tier-stratified sample
  within each larger project. This is the partial correction: dominant collections are trimmed, small studies are
  kept whole. Removed assemblies count as `project_cap` in `discover_summary.txt`.
- `oldest_frac` (default 0.1; acts with either cap): before any cap is applied, the oldest `oldest_frac` of
  what the caps will leave - by `collection_year`, assemblies without one last - is set aside and selected
  whatever project it belongs to, the rest of the quota being sampled as below.  Public collections are
  dominated by recent outbreak sequencing; without the reservation a capped sample is a thin slice of the
  last few years, which leaves the clock and the deeper nodes of each lineage poorly constrained.
- `project_balance` (default false; acts with `max_genomes`): the `max_genomes` slots are shared equally between
  projects (water-filling: projects smaller than the share keep everything, the rest is shared again). This is the
  full correction; a 3-genome study then weighs as much as a national surveillance programme.
- Both off: selection is identical to v1.2 (tier-stratified).

**discover_summary.txt** gains a "sample projects" section: sources, number of projects, effective number of
projects (inverse Simpson index, unknown = singletons) and largest-project share, for eligible and selected
assemblies, plus the 15 largest projects.

**S. pneumoniae (December 2026; 87,119 current isolates, `include_unassessed: true` pool of 86,864):**
sources biosample 50,140, assembly 22,752, run_study 14,218, owner 9. The ENA lookup split 14,227 Pathogen
Detection isolates without a BioSample project into 60 studies (otherwise one `owner:EBI` group of 12,406).

| selection | selected | projects | effective projects | top-2 share |
|---|---|---|---|---|
| all eligible | 86,864 | 713 | 12.5 | 31.7 % |
| `max_genomes: 2000` (tier-stratified) | 2,000 | 163 | 12.3 | 32.4 % |
| `project_max_genomes: 500` | 32,427 | 713 | 92.4 | 3.1 % |
| `project_max_genomes: 100` | 13,455 | 713 | 169.0 | 1.5 % |
| `max_genomes: 2000`, `project_balance: true` | 2,000 | 713 | 403.3 | 0.7 % |

Tiers in this table were approximated from reported CheckM, contig counts and assembly level (no N50 rule).

## v1.4: recombination-aware phylogeny (ClonalFrame2) and phyloAMR
With `run_phylo: true` (needs `run_poppunk: true`), every PopPUNK lineage cluster gets a Bayesian phylogeny that
accounts for recombination, and the resistance of its isolates is analysed on that tree.

**Subsampling.** ClonalFrame2 is an MCMC over trees, so one run takes a few dozen genomes: `bin/phylo_subsample.py`
keeps at most `phylo_max_genomes` (default 50) per cluster, seeded per cluster, always including the cluster
reference. With `phylo_by_project: true` the slots are shared between sample projects ("Sample projects" above),
so one study cannot fill a tree. `phylo/phylo_clusters.tsv` (`cluster, n_total, n_used, subsampled, reference,
n_projects, status`) records what was used.

**Phylogeny.** SKA2 builds the reference-mapped alignment (as for Gubbins), then ClonalFrame2
`v<clonalframe_version>` (built from source; there is no conda package) runs `clonalframe_iterations` MCMC
iterations. `bin/cf2_summary.R` discards `clonalframe_burnin` and writes, per cluster, `<cluster>.medoid.nwk`
(the sampled tree closest to the others by Kuhner-Felsenstein distance, i.e. the point estimate of the clonal
genealogy) and `<cluster>.cf2_params.tsv` (`cluster, parameter, mean, lower, upper, n_iterations, burnin, n_tips,
medoid_iteration`) for rho, delta, nu, r/m and the total branch length.

**phyloAMR.** `PHYLOAMR_LIB` installs corHMM (CRAN `corhmm_version`; the GitHub version needs RTMB, which has no
conda build) and phyloAMR (`phyloamr_version`, a commit of kylegontjes/phyloAMR) into one R library (storeDir).
`bin/phyloamr_traits.R` writes `phylo/phyloamr_traits.tsv` (`sample, drug, state, basis, source`): state 1 =
resistant, taken from the laboratory phenotype where one exists and the genotype prediction otherwise, through the
report's own `genotype_states()` and `resistance_calls()` (docs/MARKERS.md), so the states match the report.
`phylo_intermediate` decides how a laboratory I/NS call is coded. `bin/run_phyloamr.R` then runs, per cluster and
per antibiotic with at least `phyloamr_min_state` tips in each state, corHMM ancestral state reconstruction
(`phyloamr_model`, `phyloamr_node_states`) followed by `asr_transition_analysis()`, `asr_cluster_detection()` and
`asr_cluster_analysis()` (Gontjes et al. 2025, J Infect Dis, jiaf478).

**Node support.** `bin/cf2_summary.R` scores every clade of the medoid tree by the proportion of
post-burn-in ClonalFrame2 trees that contain it (`ape::prop.clades`, unrooted splits) - the clade posterior
probability, which is the support the MCMC itself provides; the pipeline does not bootstrap, because a
bootstrap would resample an alignment the point estimate was not built from. The values are written as the
Newick node labels of `<cluster>.medoid.nwk` and as `<cluster>.node_support.tsv`
(`cluster, node, is_root, n_trees, support`; `node` is the ape node index of the medoid tree), collated into
`phylo/node_support.tsv`. BactDating may re-root, so `date_tree.R` carries the support onto the dated tree by
descendant tip set rather than by node index, into the `support` column of `node_dates.tsv`.

**Dating.** With `run_dating: true` (default), `bin/date_tree.R` puts each cluster's medoid tree on a calendar
axis with BactDating (`bactdating_version`, Didelot et al. 2018, NAR 46:e134): `dating_iterations` MCMC
iterations of the `dating_model` clock, tip dates from `metadata.tsv` (`collection_year`), clusters with fewer
than `dating_min_dates` dated tips skipped. BactDating counts substitutions while ClonalFrame2 measures them
per site, so branch lengths are scaled by the cluster's SKA alignment length and the rate is reported both
ways. Because it is an MCMC, every node gets a 95 % credible interval, which is what the report draws.
Outputs per cluster: `<cluster>.dated.nwk` (branch lengths in years), `<cluster>.node_dates.tsv`
(`cluster, node, label, is_tip, date, lower, upper`; `node` is the ape node index of the dated tree) and
`<cluster>.dating.tsv` (`cluster, parameter, value`: rate per genome and per site per year, sigma, root date
and its interval, tips, dated tips, alignment length, DIC, settings), collated into `phylo/node_dates.tsv`
and `phylo/dating.tsv`.  ape numbers the nodes of a tree in the order the Newick text mentions them, so
`date_tree.R` writes the table against the tree as it is read back from disk: `node` is the ape node index
of `<cluster>.dated.nwk`, the root is `n_tips + 1`, and no branch runs backwards in time.

With `run_ne` (default true, needs `run_dating`) SKYGRID fits a maximum-likelihood skygrid to each dated
tree with mlesky (`mlesky_version`, Didelot et al. 2023, Virus Evolution 9:vead028): `ne_res` grid points
(0 = `mlesky::suggest_res`), smoothing precision `ne_tau` (0 = cross-validated), `ne_boot` parametric
bootstrap replicates for the interval, lineages under `ne_min_tips` tips skipped.  Output per cluster:
`<cluster>.ne.tsv` (`cluster, time, ne, lower, upper, tau, res, n_tips, boot`), collated into `phylo/ne.tsv`.

With `run_structure` (default true, needs `run_dating`) TREE_STRUCTURE looks for population structure
*within* each lineage, by two methods that answer different questions, with `bin/tree_structure.R`:
treestructure (`treestructure_version`, Volz et al. 2020, Syst Biol 69:884) contrasts the ordering of node
heights between clades against a Kingman coalescent null and splits only where the evidence clears a
whole-tree false discovery rate (`structure_fdr`), with no cluster smaller than `structure_min_clade` tips;
cod (`cod_version`, coalescent odds) fits a GMRF to the coalescent odds along the tree and cuts clusters
where those odds change by more than `structure_cod_threshold` (0 = chosen by the CH index), so it always
returns a partition and never a significance test. `structure_methods` selects either or both; lineages
under `structure_min_tips` tips are skipped. Because both read coalescent rates off branch durations in
years, their clusters are only as sound as the dating: a lineage with no temporal signal yields structure
that reflects the dating error, so check `dating.tsv` before using them. Outputs per cluster:
`<cluster>.structure.tsv` (`cluster, method, sample, structure_cluster, partition, psi`; `partition` is
treestructure's coarser grouping and is empty for cod, `psi` is cod's coalescent log-odds at the tip and is
empty for treestructure) and `<cluster>.structure_summary.tsv` (`cluster, n_tips, methods, ts_clusters,
ts_global_p, ts_fdr, ts_min_clade, cod_clusters, cod_neff, cod_ch, cod_method, ari`; `ts_global_p` is the
Bonferroni P-value for any structure at all, `cod_neff` the effective number of extant lineages, `ari` the
adjusted Rand index between the two partitions, empty unless both methods ran), collated into
`phylo/structure.tsv` and `phylo/structure_summary.tsv`.

**Tables** (`outdir/phylo/`, with per-cluster copies in `outdir/phylo/<cluster>/`):

| file | one row per | content |
|---|---|---|
| phyloamr_transitions.tsv | cluster x antibiotic | `status` (ok, skipped_invariant, skipped_missing_states, error), tips, resistant tips, model, log-likelihood, AIC and phyloAMR's transition statistics (gains, losses, continuations) |
| phyloamr_clusters.tsv | cluster x antibiotic x tip | phyloAMR's call: phylogenetic cluster (spread), singleton (emergence) or no feature |
| phyloamr_cluster_stats.tsv | cluster x antibiotic | number and size of clusters and singletons |
| phyloamr_states.tsv | cluster x antibiotic x tree node | parent and child states and the transition label |
| cf2_params.tsv | cluster x parameter | ClonalFrame2 posterior mean and 95 % credible interval |
| node_dates.tsv, dating.tsv | cluster x tree node, cluster x parameter | BactDating node dates with 95 % credible intervals, and the clade support carried onto the dated tree; clock rate, root date and settings |
| node_support.tsv | cluster x tree node | clade posterior support from the ClonalFrame2 MCMC |
| ne.tsv | cluster x skygrid point | effective population size through time (mlesky) with its bootstrap interval |
| structure.tsv | cluster x method x genome | within-lineage population structure: the cluster each genome falls in under treestructure and under cod |
| structure_summary.tsv | cluster | number of clusters per method, treestructure's whole-tree test, cod's effective number of extant lineages and CH index, and the agreement between the two partitions |
| phyloamr_traits.tsv, phyloamr_trait_summary.tsv | genome x antibiotic, antibiotic | the states analysed |

A cluster whose ClonalFrame2 or phyloAMR task fails is ignored (`errorStrategy ignore`), so one cluster cannot stop
a run; its rows are simply absent. Antibiotics with too little variation are skipped with a status, not an error.

**composition_area figure (report).** The share of isolates per lineage, sequence type or serotype at one location
through time, as a stacked area on [0, 1] in a PNWColors palette. Grouping `report_area_group`
(`lineage` | `mlst` | `serotype`), location `report_area_location` (default: the country with most isolates),
`report_area_palette`, `report_area_top` (groups shown; the rest become "Other"). Year bins are the report's
(`report_bin_years`, `min_year`), and bins with fewer than `report_min_n` isolates are dropped, so a fraction is
never read off a handful of genomes. The table behind it is `report/tables/composition_over_time.tsv`
(`location, bin, mid, bin_lab, group, n, total, frac`).

**lineage_dynamics figure (report).** The same location through time, in up to three panels that share one
grouping (the `report_area_top` largest groups, the rest "Other") and one palette, so a band of panel A, a line
of panel B and a background of panel C are the same isolates:

- **A** the composition_area stacked area (the standalone figure is kept as well);
- **B** the percentage of isolates R or I per group and year bin, with an "All isolates" line in black and
  a Wilson 95% interval on every point; each group also carries its own point shape, because neighbouring
  lineages take neighbouring colours of the shared palette.
  Antibiotics are `report_time_drugs`, or the `report_time_max_drugs` whose prevalence is closest to 50 %
  among the isolates shown (a drug at 0 % or 100 % everywhere has no trend). A cell (group x bin) needs
  `report_time_min_n` isolates and a group needs two such bins, so a line is never drawn through single
  genomes. Table: `report/tables/resistance_over_time.tsv`
  (`location, drug, group, bin, mid, bin_lab, k, n, pct, lo, hi, source`; `lo`/`hi` = Wilson 95%).
- **C** the clonal genealogy of one lineage (`run_phylo: true`): the BactDating tree where the cluster has
  one (x = calendar year, with each internal node's 95 % credible interval drawn behind it), else the
  ClonalFrame2 medoid tree (x = substitutions per site); laid out by `assets/amrplots/R/tree.R`, each tip
  coloured by the state phyloAMR analysed (`phylo/phyloamr_traits.tsv`: laboratory phenotype
  where one exists, else the genotype prediction) and marked, right of the tips, with the gain event it
  belongs to, in panel D's colours. Lineage `report_tree_cluster` (default: the largest in the Muller panel).
- **D** a Muller plot (ggmuller), only with `run_phylo: true`.

Trees are ladderized (`ape::ladderize`) before layout, and a grey diamond marks every node whose clade
posterior support is at least 0.9.

**lineage_trees figure (report).** The same tree panel for the `report_tree_top` largest lineages with at
least `report_tree_min_tips` genomes, one above the other, panel heights following the number of tips. With
`phylo_max_genomes` set high enough, every isolate of a lineage is on its tree. PopPUNK lineages are a flat partition, so the
  only reconstructed ancestry is *within* a lineage: every tip of a lineage's ClonalFrame2 tree carries a
  phyloAMR call (`phylo/phyloamr_clusters.tsv`), and the bands nest each phylogenetic cluster (resistance that
  spread, numbered per lineage largest first) and the pooled singletons ("emergences") inside their lineage's
  background; lineages themselves are siblings off one root, not ancestors of one another. Tips that reverted
  to susceptible are counted in the background. The antibiotic is `report_muller_drug` (default: the one with
  most isolates in spread clusters) and the location `report_muller_location` (default: all). Only genomes on
  the trees are counted - `phylo_max_genomes` subsamples each lineage - so panel C is the ancestry-resolved
  subsample, not every isolate. Table: `report/tables/muller_populations.tsv`
  (`Generation, Identity, Population, drug`).


## v1.5: putative origins of resistance, and multi-antibiotic tree annotation

### Origin of a determinant: the type of genetic change
No new tool and no new pipeline step: the origin is a join of two tables the pipeline already writes.
`mechanism` in the standardised hits separates a point mutation from an acquired gene, and
`mge_amr/amr_locations.tsv` says whether geNomad placed that gene on a mobile element.

| `origin` | rule |
|---|---|
| `Point mutation` | `mechanism` is `point` (AMRFinderPlus POINT) or `rrna` (RGI rRNA model) |
| `Plasmid` | acquired gene, `location` = `plasmid` |
| `Prophage` | acquired gene, `location` = `provirus` or `virus` |
| `Acquired gene (no MGE)` | acquired gene, `location` = `chromosome` |
| `Acquired gene (location unknown)` | acquired gene with no location row (geNomad not run) |

`mechanism` wins over `location`: a point mutation is a mutation wherever the replicon it sits on came from.
Two labels carry uncertainty deliberately. **"no MGE" is not evidence the gene is native** - it means geNomad
called no element on that contig, which also happens for an integrated element it did not detect and for a
gene on a contig too short to call. **"location unknown"** means geNomad was not run at all. Intrinsic hits
never appear: they fail `passes_filter`, as everywhere else in the report.

- **`report/tables/amr_hit_origins.tsv`**: `sample, tool, gene, gene_key, drug_class, mechanism, scope,
  contig, start, end, location, origin`. One row per passing hit.
- **`report/tables/resistance_origins.tsv`**: `drug_class, origin, n_hits, n_genomes, n_genomes_class,
  pct_hits`. The `;`-separated classes of one hit each get their own row, so a multi-class gene such as
  `erm(B)` counts under macrolide, lincosamide and streptogramin alike.
- **`resistance_origins` figure**: % of determinants by origin per drug class, the `report_origin_top_classes`
  classes in most genomes, genomes carrying the class in brackets.

### Origin per genome x antibiotic
A genome can reach the same phenotype by more than one route, so a single label per determinant is not enough
at the genome level. The antibiotic is mapped to its class through `assets/amrplots/antibiotics.tsv` and the
genome's determinants for that class are pooled into `origin_mix`: `Mutation`, `Acquired gene`,
`Mobile element` (any determinant on a plasmid or prophage), `Mutation + acquisition` (both kinds present) or
`No determinant`.

- **`report/tables/drug_origin_mix.tsv`**: `sample, drug, drug_class, origin_mix`. Bounded to the antibiotics
  the report already works with, with every QC-pass genome kept, so a genome with nothing is a visible
  `No determinant` rather than a missing row.
- **`report/tables/gain_event_origins.tsv`**: `phylo_cluster, drug, asr_cluster, kind, n_tips, origin,
  n_origins`. phyloAMR says *where on the tree* resistance appeared; this says *what kind of change* it was,
  by pooling the determinants of that event's tips. An event whose tips disagree is `Mixed`, with `n_origins`
  giving the count - that is signal, not noise: one clade reached by different routes.

### Tree annotation columns
`lineage_dynamics` panel C and every panel of `lineage_trees` now carry columns right of the tips:

1. **One square per antibiotic**, in the same susceptible/resistant vocabulary as the tip points (lab
   phenotype where known, else predicted). Antibiotics are `report_tree_drugs`, or by default up to
   `report_tree_max_drugs` chosen automatically: those that vary across the tips first (closest to 50%
   resistant first), then ones every tip is resistant to. A drug no tip is resistant to is left out - an
   all-susceptible column costs width and says nothing - but naming it in `report_tree_drugs` shows it anyway.
2. **The origin column** (`report_tree_origin`), the `origin_mix` above for `report_tree_origin_drug`
   (default: the Muller panel's antibiotic).
3. **The class-burden bar** (`report_tree_classes`), the number of drug classes the genome has a determinant
   for, scaled to the largest on that tree; the header gives the range.

Columns are placed as multiples of the axis range, so the same code lays them out whether x is a calendar year
or substitutions per site. Headers are drawn into the top margin with clipping off, because their height is
text rather than data and no axis expansion clears them on a tree of every size.

### New params
`report_tree_drugs` (''), `report_tree_max_drugs` (8), `report_tree_classes` (true), `report_tree_origin`
(true), `report_tree_origin_drug` (''), `report_origin_top_classes` (14). No new software: `r-ggnewscale` was
already in the REPORT environment, and the origin tables need only `amr_locations.tsv`, already staged there.

## v1.6: whole genomes by default, batch archives, AllTheBacteria

### Whole, closed genomes by default
`assembly_levels` (default `complete,chromosome`) selects only NCBI Complete Genome and Chromosome assemblies
("Quality tiers" above). A closed genome is `high` unless its own reported CheckM fails `min_completeness` /
`max_contamination`. Drafts stay in `candidates.tsv`, tiered as before, with `level_scaffold` / `level_contig` /
`level_unknown` among the "not selected" reasons of `discover_summary.txt`, which also counts assemblies per level.
`assembly_levels: all` restores the earlier selection. A `--accessions` list or a `--resolution` table is used as
given (no level filter).

### Fewer files
Per-genome raw outputs are batch archives (Directory layout): for N genomes and batch size B the annotation writes
about 4 × N / B files instead of about 13 × N, and nothing is unpacked to collate them.

### AllTheBacteria
With `atb` in `sources` (species mode), `ATB_QUERY` (`modules/atb.nf`) runs atb-cli: `atb fetch` puts the ATB
metadata tables and their index in `atb_data_dir` once (default `<launchDir>/databases/atb`, reused), then
`atb query --species <species> --has-assembly [--hq-only] --columns <atb_columns>`. `bin/atb_genomes.py normalise`
writes `discover/atb_genomes.tsv`:

`sample, run_accession, assembly_accession, species, sylph_species, scientific_name, hq_filter, dataset, url,
genome_length, n_contigs, contig_n50, checkm_completeness, checkm_contamination, gc_percent, mlst_scheme, mlst_st,
country, collection_date`

(`species` = sylph's GTDB r214 name without alphabetic clade suffixes, `Enterococcus_B faecium` →
`Enterococcus faecium`; `gc_percent` = CheckM2 GC fraction × 100.) DISCOVER adds one candidate per ATB sample
(`sources` = `atb`, accession = BioSample, `assembly_level` = `Contig`, CheckM2 as `checkm_source` = `atb`,
`collection_year` from the ENA collection date) and tiers it with the same rules; `atb_not_hq` is added to
`tier_reason` when ATB's own `hq_filter` is not PASS (only seen with `atb_hq_only: false`). BioSample
deduplication keeps the NCBI assembly when an isolate is in both (`representative_key`: NCBI before ATB right after
tier and status), so ATB adds isolates that have reads but no NCBI assembly. Selected ATB assemblies are listed in
`discover/selected_atb.tsv` (`sample, url`) instead of `selected_accessions.txt`; `ATB_DOWNLOAD` saves them as
`<genome_store>/genomes/<BioSample>.fna.gz` (resumed, gzip-checked, kept across runs) and writes
`fetch/atb_manifest.tsv` and an `atb_metadata.tsv` with the `metadata.tsv` columns (`species`, `collection_year`,
`country`, `mlst` = `MLST.<scheme>.<ST>`, `metadata_sources` = `atb`), merged into the metadata that QC and the
report read. FETCH_METADATA, BioSample attributes and BV-BRC AST are NCBI/BV-BRC lookups and do not cover ATB-only
isolates.

Because ATB assemblies are short-read Shovill drafts, none is selected under the default `assembly_levels`; use e.g.
`assembly_levels: complete,chromosome,contig` (closed genomes plus ATB and NCBI drafts) or
`sources: atb` with `assembly_levels: contig` (ATB only, uniformly assembled).

Params: `atb_bin` (`atb`), `atb_data_dir` (`<launchDir>/databases/atb`), `atb_hq_only` (true), `atb_tables` (the core tables without
AMRFinderPlus, plus `ena_20250506.parquet` for country and collection date), `atb_columns`,
`atb_download_threads` (4).
