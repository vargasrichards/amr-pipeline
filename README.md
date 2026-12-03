# bacterial-amr-genomes (Nextflow DSL2, Nextflow >= 25.10.4)

For one bacterial species, this pipeline:
1. finds every public assembly in **NCBI Datasets** and **BV-BRC** and assigns quality tiers from the metrics each source reports;
2. downloads the high and medium-high quality assemblies;
3. runs **fast QC**;
4. annotates each passing genome with **AMRFinderPlus** (`--organism`, point mutations), **RGI** (CARD, filters adapted to
   assemblies) and **geNomad** (plasmids, proviruses, viruses);
5. finds which AMR genes sit on mobile elements, compares RGI with AMRFinderPlus, and draws report figures with a
   modular R library.

Every published table is defined in [`docs/CONTRACT.md`](docs/CONTRACT.md).

```
--species 'Genus species' | --taxon <taxid>          --accessions <file>
        |                                                  |
  DISCOVER  NCBI Datasets v2 + BV-BRC -> candidates.tsv (tiers)
        +-----------------> selected accessions <----------+
  FETCH_RESOLVE -> FETCH_PREPARE -> FETCH_DOWNLOAD x shards -> FETCH_MERGE      FETCH_METADATA (+ BV-BRC lab AST)
  GENOME_QC   seqkit | species-relative length/GC | skani species check | CheckM2 only where needed
  ANNOTATION  AMRFINDER_ORGANISM | RGI_MAIN | GENOMAD   (batches of annot_batch_size genomes)
              -> COLLATE_* (CONTRACT tables) -> AMR_LOCATIONS (AMR on plasmid/provirus) -> COMPARE_TOOLS
  REPORT      assets/amrplots (R): QC, AMR prevalence, RGI vs AMRFinderPlus, MGE, maps, trends, phenotypes
  optional    nf-core/funcscan | PopPUNK -> SKA2 -> Gubbins   (off by default)
```

## Design choices
- **Quality is decided before download.** `DISCOVER` reads the CheckM completeness/contamination, contig count, N50,
  assembly level, the NCBI ANI taxonomy check and the atypical/MAG flags that NCBI and BV-BRC already report. It assigns
  each assembly one tier: `high`, `medium_high`, `low`, `unassessed` or `excluded` (rules in CONTRACT). Only the
  selected tiers are downloaded.
- **Fast QC.** After download, every genome gets seqkit statistics plus species-relative length and GC checks, which take
  seconds per batch of 250. An optional skani ANI check against the species reference confirms the species.
  CheckM2, the slow step, runs only on genomes with no reported CheckM (`checkm2_mode = missing`). With the default
  `include_unassessed = false` these genomes are never downloaded, so CheckM2 does not run at all.
  - For *S. pneumoniae*, 67,724 of the 87,385 public assemblies have no reported CheckM. Setting
    `include_unassessed = true` would run CheckM2 on all of them.
  - Fastest option: `checkm2_mode = none` with `allow_missing_checkm = true`. This keeps the seqkit, length, GC and skani
    checks but does not require CheckM.
- **RGI filters adapted to assemblies.**
  - RGI runs with `-t contig -a DIAMOND --local --clean`, plus `--low_quality` for draft assemblies (partial genes at
    contig ends). CARD is loaded once and staged read-only.
  - Loose hits are dropped. Protein homolog models must reach ≥90% identity and ≥80% reference length.
  - Variant and rRNA models are kept only if the model's organism or name matches the genome's genus. In 8,355
    pneumococci this removed 8,347 *M. tuberculosis* rpoC and 8,369 low-identity vanY artefacts.
  - Species-specific intrinsic genes (`assets/intrinsic_genes.tsv`) are flagged rather than counted.
- **AMRFinderPlus** uses `--organism` when the species or genus has a curated catalogue (mapped automatically from
  `amrfinder -l`), and `--plus`. Plus-scope and stress/virulence rows are kept but marked `passes_filter = false`.
- **geNomad** runs `end-to-end --cleanup --splits genomad_splits`. Splitting the mmseqs2 search bounds memory; without it,
  SLURM jobs fail at `mmseqs prefilter`. Only the summary directory is kept, and each genome gets a status, so one
  failure does not stop a batch.
- **Harmonised drug classes** (`assets/drug_class_map.tsv`) and **gene aliases** (`assets/gene_aliases.tsv`) let the two AMR
  tools be compared at class and gene level. Real disagreements stay visible in `compare/`. For example, in
  pneumococci RGI's *mef(E)* and AMRFinderPlus's *mef(A)*/*msr(D)* are called in largely different genomes.
- **Batching** keeps a run to about 10^3 scheduler jobs rather than 10^5:
  - QC uses `qc_batch_size` genomes per job (default 250); annotation uses `annot_batch_size` (default 50).
  - Batches are sorted by accession, so `-resume` hits.
  - Downloads go to a persistent `genome_store` and resume per shard.

## Running on the HPC
```bash
# once, on the login node (internet)
conda create -n nextflow -c conda-forge -c bioconda 'nextflow>=25.10.4' openjdk=17
conda activate nextflow
mkdir -p ~/db && cd ~/db
amrfinder_update -d ~/db/amrfinder                                   # needs the amrfinderplus env, or let the pipeline do it
curl -LO https://card.mcmaster.ca/download/0/broadstreet-v4.0.2.tar.bz2 && mkdir -p card && mv broadstreet-v4.0.2.tar.bz2 card/
genomad download-database ~/databases                                # ~1.4 GB -> ~/databases/genomad_db
# skani reference: species type strain, e.g. S. pneumoniae NCTC 7465 = GCF_001457635.1 (tests/data/reference/)

# each run
mkdir -p ~/amr_run/logs && cd ~/amr_run
cp $PIPELINE_DIR/params.hpc.yaml .            # edit species, outdir, database paths
sbatch $PIPELINE_DIR/run_pipeline.sbatch params.hpc.yaml
```
- **Profiles:** `slurm` combined with one of `conda`, `mamba`, `singularity` or `apptainer`; `local`; `test` (6 genomes,
  species mode).
- **Head job:** runs discovery and the rate-limited downloads (`internet_executor = local`). Keep `ncbi_rps` ≤ 4
  (≤ 9 with `NCBI_API_KEY`).
- **Pilot first:** run with `max_genomes: 200`, then tune resources from `pipeline_info/trace.tsv` (`peak_rss`,
  `realtime`) in `conf/base.config`.
- **Relaunch:** re-running the same `sbatch` command resumes the run.

## Key parameters (full list with defaults in `nextflow.config`)
| group | params |
|---|---|
| target | `species` / `taxon` / `accessions` / `resolution`, `outdir`, `genome_store` |
| selection | `sources` (ncbi,bvbrc), `min_tier`, `include_unassessed`, `allow_atypical`, `max_genomes`, `sample_seed`, tier thresholds (`high_*`, `min_completeness`, `max_contamination`, `max_contigs`, `min_n50`) |
| QC | `checkm2_mode`, `checkm2_db`, `allow_missing_checkm`, `skani_reference`, `skani_min_ani`, `skani_min_af`, `length_tolerance`, `gc_tolerance`, `max_n_fraction`, `qc_batch_size` |
| AMRFinderPlus | `run_amrfinder`, `amrfinder_db`, `amrfinder_plus` |
| RGI | `run_rgi`, `card_db`, `card_version`, `rgi_low_quality`, `rgi_include_loose`, `rgi_include_nudge`, `rgi_min_identity`, `rgi_min_coverage`, `rgi_variant_genus` |
| geNomad | `run_genomad`, `genomad_db`, `genomad_splits`, `genomad_mode` |
| report | `run_report`, `report_min_n`, `report_bin_years` |

## Outputs (`outdir/`; schemas in docs/CONTRACT.md)
- `discover/`: `candidates.tsv` (every assembly with its tier and the reason), `discover_summary.txt`.
- `fetch/`, `metadata/`: `metadata.tsv` and `phenotypes_collapsed.tsv` (BV-BRC laboratory AST).
- `qc/`: `qc_summary.tsv` (per-genome metrics and `fail_reasons`), `qc_report.txt`.
- `amrfinder/`, `rgi/`: standardised long hits, gene and class presence matrices, per-genome summaries, per-genome raw
  output.
- `genomad/`: `genomad_elements.tsv`, `genomad_genome_summary.tsv`, per-genome summaries.
- `mge_amr/amr_locations.tsv`: each AMR gene located on the chromosome, a plasmid, a provirus or a virus.
- `compare/`: RGI vs AMRFinderPlus gene- and class-level concordance (Cohen's kappa) and the discordant calls.
- `report/`: `figures/*.png|pdf`, `tables/*.tsv`, `report_index.md`.
- `pipeline_info/`: trace, timeline, report and DAG.

## Extending
- **Plots:** `assets/amrplots/` is a documented R module (readers, statistics, marker states, QC, AMR, concordance, MGE,
  maps and phenotype figures). `bin/make_report.R` is its command-line driver and can be run on any finished `outdir`.
  See `assets/amrplots/README.md`.
- **Species-specific genotype states:** add `assets/marker_sets/<Species_key>.tsv` (the pneumococcal set is included).
  Without it, states come from the harmonised drug classes.
- **New tool:** add a module that writes `<tool>_hits.tsv` in the CONTRACT schema. Presence matrices, comparisons and
  plots then work unchanged.
- **Interface docs:** each component documents its interface and tests in `docs/tracks/*.md`.

## Testing
- `nextflow lint main.nf modules/*.nf nextflow.config conf/base.config`
- `nextflow run main.nf -stub -profile local --species 'Streptococcus pneumoniae' --max_genomes 5`: the full DAG,
  offline.
- Unit and integration tests: `python -m pytest tests/retrieval`, `python tests/annotation/check_contract.py`,
  `bash tests/plotting/run_tests.sh`.
- `tests/integration/local.config`: a real end-to-end run on a laptop, using pre-built conda environments (see the
  header of that file).

## Caveats
- Container tags in `conf/base.config` follow current bioconda builds but were not pulled here. The conda specs are the
  tested-by-name fallback. REPORT has no public container; use Wave (`wave.strategy = 'conda'`) or a custom image with
  singularity.
- CheckM2 integration is unit-tested and stub-tested, but CheckM2 itself was not run in development (its database is
  ~3 GB).
- BV-BRC-only assemblies (no NCBI accession) are listed in `discover/bvbrc_genomes.tsv` but not downloaded.
- geNomad "plasmid" calls in draft genomes include plasmid-like integrative elements (e.g. pneumococcal Tn916-family
  contigs). Interpret them as plasmid-like MGEs.
- Restricting RGI variant models to the target genus also drops valid mutation calls whose best CARD model comes from
  another genus (e.g. *K. pneumoniae* gyrA/parC). AMRFinderPlus `--organism` covers these.
