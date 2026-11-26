# bacterial-amr-genomes (Nextflow DSL2, Nextflow >= 25.10.4)

NCBI assemblies of **any bacterial species** -> retrieval with the corrected `fetch_genomes.py`
(paginated NCBI Datasets v2 resolve) -> small QC -> three independent branches that run concurrently.

```
accessions ──► FETCH_RESOLVE ──► FETCH_PREPARE (seed old genomes) ──► FETCH_DOWNLOAD ×N shards ──► FETCH_MERGE
                     └──────────► FETCH_METADATA (NCBI + BV-BRC, alongside downloads)        │
                                                                                              ▼
                              CHECKM2_PREDICT + SEQKIT_STATS (batches of 250) ──► QC_SUMMARY (species-aware)
                                                                                              │ QC-pass genomes
             ┌────────────────────────────────┬───────────────────────────────────────────────┤
             ▼                                ▼                                               ▼
   nf-core/funcscan 4.0.0           AMRFINDER_ORGANISM                    POPPUNK_ASSIGN (species with a DB, e.g. GPS)
   (nested run, SLURM arrays)       (--organism per species,              POPPUNK_DENOVO (other species, optional)
   ARG [+AMP/BGC]                    point mutations)                         └► MAKE_CLUSTERS ► SKA_ALIGN ► GUBBINS (per lineage)
```

## Why this order
* **QC before everything else.** Contaminated or incomplete assemblies inflate ARG calls and break PopPUNK
  model fits / Gubbins alignments. QC is cheap (CheckM2 + seqkit, batched), so it gates all three branches.
* **Metadata runs during downloads.** It only needs `resolution.tsv`; its NCBI ANI taxonomy check feeds QC.
* **funcscan, AMRFinderPlus(--organism) and PopPUNK/Gubbins are independent** and start as soon as QC finishes.
* **Gubbins only within lineages.** Recombination detection is only meaningful between closely related genomes,
  so it runs per species × PopPUNK cluster (GPSC for pneumococcus), not across a species or collection.

## Multi-species design
| Step | How species are handled |
|---|---|
| QC | CheckM2 completeness/contamination (species-agnostic). Genome length checked against the median of the genome's **own species** (`length_tolerance`, only if ≥ `min_species_n_length` genomes; otherwise recorded as `not_assessed`). NCBI ANI taxonomy check `Failed` → fail. Optional `include_species` / `exclude_species` regex. |
| funcscan | Species-agnostic ARG screening (AMRFinderPlus without `--organism`, RGI, ABRicate, fARGene; hAMRonization/argNorm summary). |
| AMRFINDER_ORGANISM | `--organism` mapped per species from `amrfinder -l` (exact `Genus_species`, else genus; *Shigella* → *Escherichia*); species without a curated catalogue run without it (see `organism_used.tsv`). |
| PopPUNK | Per species: reference DB from `poppunk_db_sheet` (CSV `species,db,external_clusters`), else de novo (`--create-db` → `--fit-model dbscan` → `refine`) when `poppunk_denovo` and n ≥ `poppunk_denovo_min`. Other species are logged and not clustered. |
| Gubbins | Per `<species>__<GPSCx|PPx>` cluster with ≥ `gubbins_min_size` genomes; > `gubbins_max_size` subsampled reproducibly (flagged in `lineages/cluster_summary.tsv`). |

## HPC optimisations
* **Persistent, resumable genome store.** Downloads land in `genome_store/` (not the work dir) using the script's own
  per-shard resume; paths are stable, so `-resume` caching downstream survives relaunches. Re-launching retries only
  missing genomes. `seed_genome_dirs` re-uses genomes from the earlier run (exact accession matches only by default).
* **NCBI rate budget shared across all clients:** per-shard rps = (`ncbi_rps` − `metadata_rps`) / `download_parallel`.
* **Network steps run in the head job** (`internet_executor = 'local'`) because compute nodes often lack internet.
* **Batching instead of 10^4 tiny jobs:** CheckM2/seqkit (250 genomes/job), AMRFinderPlus (50/job, per species).
  Batches are sorted, so they are identical between runs and `-resume` hits.
* **funcscan right-sized + SLURM job arrays** (`conf/funcscan_hpc.config`): funcscan defaults are sized for metagenomes
  (e.g. 6 cpus / 36 GB per medium task); per-sample tasks get 1–2 cpus / 1–6 GB and are submitted as arrays of 100.
* **Resources scale with input size** for PopPUNK (genomes per species) and SKA/Gubbins (genomes per cluster), with
  memory/time escalation on retry; a failing Gubbins cluster is ignored after 2 retries instead of stopping the run.
* `process.scratch` (node-local `$TMPDIR`), `resourceLimits`, `queueSize`, `submitRateLimit` in `nextflow.config`.

## Running on the cluster
```bash
# once
conda create -n nextflow -c conda-forge -c bioconda 'nextflow>=25.10.4' openjdk=17
nextflow pull nf-core/funcscan -r 4.0.0          # on the login node if compute nodes lack internet
# PopPUNK reference DBs: e.g. GPS (S. pneumoniae) from the GlobalPneumoSeq GitHub page / bacpop.org/poppunk-databases
#   GPS v11+ requires PopPUNK >= 2.7.7 (pipeline pins 2.7.8)
cp assets/poppunk_db_sheet.example.csv ~/db/poppunk_db_sheet.csv   # edit paths

# run (head job submits everything else)
mkdir -p ~/amr_run/logs && cd ~/amr_run
sbatch $PIPELINE_DIR/run_pipeline.sbatch params.hpc.yaml
```
Profiles: `slurm` + one of `conda` | `mamba` | `singularity` | `apptainer`; `local`; `test` (10-genome multi-species set).
Stub dry-run of the whole DAG: `nextflow run main.nf -stub -profile local --accessions tests/stub_accessions.tsv ...`

## Key outputs (`outdir/`)
`fetch/` resolution.tsv, genome_manifest.tsv, fetch_summary.txt, download_failures.tsv ·
`metadata/` metadata.tsv ·
`qc/` qc_summary.tsv, qc_report.txt, species_summary.tsv ·
`funcscan/` nf-core/funcscan results (hAMRonization summary under `reports/`) · `funcscan_run/` samplesheet, params, log ·
`amrfinderplus_organism/` amrfinder_organism_all.tsv, organism_used.tsv ·
`poppunk/<species>/` · `lineages/` sample_lineages.tsv, cluster_summary.tsv · `gubbins/<cluster>/` trees, recombination GFF, masked alignment ·
`pipeline_info/` trace/timeline/report (use trace `peak_rss`/`realtime` to tune resources).

## Caveats
* Container tags in `conf/base.config` were derived from current bioconda builds (version--build) and were not pulled here;
  the conda specs are the tested-by-name fallback.
* funcscan downloads the latest CARD/AMRFinderPlus DBs unless pinned (`arg_rgi_db`, `arg_amrfinderplus_db` in
  `assets/funcscan_params.yaml`); pin them to keep results comparable with earlier standalone runs (CARD 4.0.2).
* De novo PopPUNK fits should be inspected (fit plots in `poppunk/<species>/`) before lineages are interpreted.
* Seeded genomes keep the provenance of the earlier run (no sha256 in the manifest).
