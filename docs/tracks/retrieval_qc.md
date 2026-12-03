# Track: Retrieval QC

Owns `bin/discover_assemblies.py`, `bin/qc_summary.py`, `bin/fetch_genomes.py` (minimal edits), `modules/discover.nf`,
`modules/fetch.nf`, `modules/qc.nf`, `tests/retrieval/`, and this file. Schemas follow `docs/CONTRACT.md`.

## Processes and subworkflow

### modules/discover.nf
| process | labels | input | output (emit) |
|---|---|---|---|
| `DISCOVER` | `internet`, `process_single` | `val target` (params.species or params.taxon; used for the tag) | `path 'discover/candidates.tsv'` (`candidates`), `path 'discover/selected_accessions.txt'` (`accessions`), `path 'discover/discover_summary.txt'` (`summary`), `path 'discover/ncbi_reports.tsv'` (`ncbi_reports`), `path 'discover/bvbrc_genomes.tsv'` (`bvbrc_genomes`), `path 'discover/discover_provenance.json'` (`provenance`) |

Published to `${params.outdir}/discover/`. `accessions` (one accession per line) goes straight into
`FETCH_RESOLVE(path accessions)`; `fetch_genomes.py resolve/download` are unchanged.
Under `-stub`, the script runs `--stub`: synthetic records go through the same tiering and selection code, with no network access.

### modules/fetch.nf (only FETCH_METADATA changed)
| process | input | output (emit) |
|---|---|---|
| `FETCH_RESOLVE`, `FETCH_PREPARE`, `FETCH_DOWNLOAD`, `FETCH_MERGE` | unchanged | unchanged |
| `FETCH_METADATA` | `path resolution, stageAs: 'meta/resolution.tsv'` | `path 'meta/metadata.tsv'` (`metadata`), `path 'meta/bvbrc_amr_phenotypes.tsv'` (`phenotypes`), `path 'meta/phenotypes_collapsed.tsv'` (`phenotypes_collapsed`), `path 'meta/*.{tsv,json,txt}'` (`all`) |

`FETCH_METADATA` always requests `ncbi,bvbrc,bvbrc_amr`: the sources in `params.metadata_sources` plus those three.
`phenotypes_collapsed.tsv` (`sample, antibiotic, phenotype, n_records`) uses laboratory-method rows only. Phenotypes are
normalised to `Resistant|Intermediate|Susceptible|Nonsusceptible`, with susceptible-dose-dependent mapped to
`Intermediate`. Rows with an empty phenotype are dropped. Several different calls for one sample x antibiotic give `conflict`.

### modules/qc.nf
| process | labels | input | output (emit) |
|---|---|---|---|
| `QC_CHECKM2_TODO` | `process_single` | `path manifest`, `path candidates` (or `[]`), `path metadata` (or `[]`) | `path 'checkm2_todo.txt'` (`todo`) |
| `CHECKM2_DATABASE` | `internet`, `process_single` | **`val trigger`** (new: the DB is downloaded only when a genome needs CheckM2) | `path 'checkm2_db/**/*.dmnd'` (`db`) |
| `CHECKM2_PREDICT` | `process_medium` | `path genomes, stageAs: 'genomes/*'`, `path db` | `path 'quality_report.tsv'` (`report`) |
| `SEQKIT_STATS` | `process_low` | `path genomes, stageAs: 'genomes/*'` | `path 'seqkit_stats.tsv'` (`stats`) |
| `SKANI_DIST` (new) | `process_low` | `path genomes, stageAs: 'genomes/*'`, `path reference` | `path 'skani_dist.tsv'` (`tsv`) |
| `QC_SUMMARY` | `process_single` | `path reports` (CheckM2, or `[]`), `path stats`, `path skani` (or `[]`), `path manifest`, `path candidates` (or `[]`), `path metadata` (or `[]`) | `path 'qc_summary.tsv'` (`summary`), `path 'qc_pass.tsv'` (`pass`), `path 'species_summary.tsv'` (`species`), `path 'qc_report.txt'` (`report`) |

**Subworkflow `GENOME_QC`** (recommended entry point for main.nf):
```
take:  genomes     queue  tuple(sample, fna.gz)   // genome_manifest rows with fna_path
       manifest    value  fetch/genome_manifest.tsv
       candidates  value  discover/candidates.tsv  | channel.value([])  (accession mode)
       metadata    value  metadata/metadata.tsv    | channel.value([])
emit:  summary, pass, species, report               // qc/ files
```
Wiring used in `tests/retrieval/main.nf`, which can be copied into main.nf:
```groovy
include { DISCOVER }  from './modules/discover'
include { GENOME_QC } from './modules/qc'
if (params.species || params.taxon) { DISCOVER(params.species ?: params.taxon); ch_acc = DISCOVER.out.accessions; ch_cand = DISCOVER.out.candidates }
else { ch_acc = channel.value(file(params.accessions, checkIfExists: true)); ch_cand = channel.value([]) }
FETCH_RESOLVE(ch_acc) ... FETCH_MERGE(...); FETCH_METADATA(FETCH_RESOLVE.out.resolution)
ch_genomes = FETCH_MERGE.out.manifest.splitCsv(header: true, sep: '\t').filter { r -> r.fna_path }
                 .map { r -> tuple(r.requested, file(r.fna_path, checkIfExists: true)) }
GENOME_QC(ch_genomes, FETCH_MERGE.out.manifest, ch_cand, FETCH_METADATA.out.metadata)
ch_pass = GENOME_QC.out.pass   // sample, species, species_key  (as before)
```
**Breaking change for main.nf (integration):** the old direct calls `CHECKM2_DATABASE()` and the 4-input
`QC_SUMMARY(...)` no longer match. Replace the whole QC block with `GENOME_QC`.

## Params read
- DISCOVER: `species`, `taxon`, `sources`, `min_tier`, `include_unassessed`, `allow_atypical`, `max_genomes`, `sample_seed`,
  `high_min_completeness`, `high_max_contamination`, `high_max_contigs`, `min_completeness`, `max_contamination`,
  `max_contigs`, `min_n50`, `ncbi_rps`, `outdir`, `publish_mode`.
- FETCH_METADATA: `metadata_sources`, `metadata_rps`.
- GENOME_QC / QC_*: `checkm2_mode`, `checkm2_db`, `checkm2_lowmem`, `qc_batch_size`, `skani_reference`, `skani_min_ani`,
  `skani_min_af`, `length_tolerance`, `gc_tolerance`, `max_n_fraction`, `min_species_n_length`, `fail_ani_mismatch`,
  `include_species`, `exclude_species`, `species`, `allow_atypical`, plus the tier thresholds above.
- Not in the CONTRACT params list but still read, and present in the current nextflow.config: `min_species_n_length`, `fail_ani_mismatch`,
  `include_species`, `exclude_species`, `qc_batch_size`, `checkm2_db`, `checkm2_lowmem`, `metadata_sources`,
  `metadata_rps`, `ncbi_rps`. The contract default `min_n50 = 20000` replaces the current config value 0.
- The complete list with contract defaults is in `tests/retrieval/nextflow.config`.

## Software
| process | conda | container |
|---|---|---|
| DISCOVER, QC_CHECKM2_TODO, QC_SUMMARY, FETCH_* | `conda-forge::python=3.11` (stdlib only) | `docker.io/library/python:3.11-slim` |
| SEQKIT_STATS | `bioconda::seqkit=2.14.0` (needs the `sum_n` column) | `quay.io/biocontainers/seqkit:2.14.0--hb192632_0` (existing) |
| SKANI_DIST | `bioconda::skani=0.4.0` (version tested locally) | biocontainers `skani:0.4.0` image (build tag not verified here) |
| CHECKM2_* | `bioconda::checkm2=1.1.0` (existing) | `quay.io/biocontainers/checkm2:1.1.0--pyhdfd78af_3` (existing) |

`conf/base.config` selects by name `'FETCH_.*|QC_SUMMARY|MAKE_CLUSTERS'`. Integration should add `DISCOVER`, `QC_CHECKM2_TODO` and
`SKANI_DIST`.

## Expected resources
- DISCOVER: one task. *S. pneumoniae* (99,062 NCBI reports, 32,459 BV-BRC records) took 250.9 s wall time locally at
  `--rps 4`. Peak RSS was 609 MB when re-tiering the same tables offline (`--from-tables`). `process_single` (2 GB) is enough.
  *S. pseudopneumoniae* took 3.6 s.
- SEQKIT_STATS: under 0.1 s for 12 genomes. SKANI_DIST: under 0.1 s for 12 genomes vs 1 reference.
- QC_SUMMARY: seconds.
- CheckM2 dominates the cost when `include_unassessed=true`. For *S. pneumoniae*, 67,724 of the 87,385 unique assemblies have
  no reported CheckM from NCBI or BV-BRC (`unassessed`), so `checkm2_mode=missing` would run CheckM2 on all of them.

## Behaviour notes (discover_assemblies.py)
- The target is resolved to a taxid with NCBI `taxonomy/taxon`. NCBI `genome/taxon/<taxid>/dataset_report` is called with
  `page_size=1000` + `page_token` and `filters.assembly_source=all`; `total_count` is checked against the reports received.
  BV-BRC is queried by `eq(taxon_lineage_ids,<taxid>)` with `limit(25000,offset)`. Accessions found only in BV-BRC are looked up at
  NCBI by accession (batches of 50) to get their status and organism.
- `api-key` (env `NCBI_API_KEY`) is sent only to NCBI. The HTTP layer is reused from `fetch_genomes.py`.
- GCA/GCF pairs and versions are collapsed with a union-find on the 9-digit assembly number plus `paired_accession`.
  Preference order: live GCF > live GCA > any GCF > any GCA (highest version first). A GCF known only through the GCA's
  `paired_assembly.status` counts as live.
- BV-BRC records without an `assembly_accession` (BV-BRC's own assemblies) and `genome_status=Plasmid` records are
  kept in `bvbrc_genomes.tsv` but not used. Among several BV-BRC records for one assembly the order is: not plasmid,
  not Deprecated, Good quality, then longest.
- MAG flag: an NCBI atypical warning mentioning metagenome, a BioSample package `MIMAG|MISAG|MIUVIG`, a BioSample attribute
  `metagenome_source`/`derived_from_metagenome`/`environmental_sample=yes`, or an organism name with `metagenome`/`uncultured`.
- GC is computed from NCBI `gc_count/atgc_count`, because NCBI `gc_percent` is rounded to an integer. BV-BRC `gc_content` is the fallback.
- Tiers follow the contract exactly. Extra `tier_reason` labels: `contigs_unknown`/`n50_unknown` (low tier), plus informational
  `ncbi_suppressed` and `not_at_ncbi`.
- Selection adds one rule to the contract: assemblies that are not `current` at NCBI are not selected (`not_live_at_ncbi`)
  unless `--include-suppressed` is given. `max_genomes` gives each non-empty eligible tier 1 slot, then shares the rest
  in proportion to tier size (largest remainder). Within a tier the sample is drawn with `random.Random("<seed>:<tier>")`
  from accessions sorted by accession.
- `--from-tables ncbi_reports.tsv bvbrc_genomes.tsv` re-tiers offline. For *S. pneumoniae* it reproduced the live selection
  and every summary count exactly.

## Behaviour notes (qc_summary.py)
- Reported CheckM comes from candidates.tsv; if a genome has none there, metadata.tsv (`ncbi_checkm_*`, then
  `bvbrc_checkm_*`) is used. In accession mode, without candidates, tier, ANI status and atypical flag are recomputed from
  metadata.tsv with the same `assign_tier()`. `fetch_genomes.py` now adds `ncbi_atypical` and `ncbi_atypical_reasons` to
  metadata.tsv for this purpose.
- Species medians for `length_ratio`/`gc_delta` come from high + medium_high candidates of the same species when at least
  `min_species_n_length` exist. Otherwise the downloaded genomes are used (at least `min_species_n_length`); otherwise the
  checks are not applied and the columns are left empty. `species_summary.tsv` records which source was used (`reference`, `n_reference`).
- `no_checkm` fails a genome that has no value from any source. `--allow-missing-checkm` turns this off.
- skani writes no line below about 80% ANI. A genome with no line fails `skani_species`.

## Tests run (commands and observed results)
All logs are in `tests/retrieval/logs/`.

1. Unit tests (42): `python -m pytest tests/retrieval -q`. **42 passed** (tiering, pair collapsing, species normalisation,
   selection/allocation, MAG evidence, CheckM merge, every fail label and its boundaries, species reference, seqkit reader,
   phenotype collapse, stub end-to-end). They also pass under `-W error::ResourceWarning`.
2. Live discovery, *S. pseudopneumoniae*:
   `discover_assemblies.py --species 'Streptococcus pseudopneumoniae' --outdir ...`: **3.6 s**. 369 NCBI taxon reports
   + 7 accession lookups. 128 BV-BRC records (5 without an assembly accession, 1 plasmid, 122 usable). **198 unique assemblies**
   (ncbi 76, bvbrc 7, both 115). Tiers: high 84, medium_high 66, unassessed 1, low 34, excluded 13 (species_mismatch 7:
   BV-BRC-only assemblies NCBI now calls *S. mitis*/*S. oralis*; atypical 4; mag 2). **151 selected.** The 7 suppressed
   RefSeq GCFs fell back to their live GCAs.
3. Live discovery, *S. pneumoniae*:
   `discover_assemblies.py --species 'Streptococcus pneumoniae' --max-genomes 12 --outdir ...`: **250.9 s**.
   99,062 NCBI taxon reports + 16 accession lookups. 32,459 BV-BRC records (19,483 without an assembly accession, 6 plasmid,
   12,973 usable). **87,385 unique assemblies** (ncbi 74,691, bvbrc 26, both 12,668).
   Tiers (ncbi / bvbrc / both = total):
   high 6,660 / 10 / 10,943 = 17,613; medium_high 211 / 0 / 1,157 = 1,368; unassessed 67,724 / 0 / 0 = 67,724;
   low 65 / 0 / 420 = 485; excluded 31 / 16 / 148 = 195 (atypical 179, ani_failed 60, species_mismatch 16).
   Selected 12 (high 3, medium_high 1, unassessed 8). Not selected: max_genomes_cap 86,683, tier_low 485, tier_excluded 195,
   not_live_at_ncbi 10.
4. Download of the 12: `fetch_genomes.py resolve tests/data/discover/selected_accessions.txt tests/data` → 12 ok/exact.
   `download --threads 2 --rps 3` → 12 ok, 0 failed. `merge` → ok/ok 12. Total 11 s.
   `merge_fetch.py` → `tests/data/fetch/genome_manifest.tsv` (12 downloaded).
   `fetch_genomes.py metadata ... --sources ncbi,bvbrc,bvbrc_amr` → 12 accessions, 3 with a BV-BRC record. 89 AMR rows
   (9 laboratory, 80 computational) → `phenotypes_collapsed.tsv` with 7 calls; 2 laboratory rows had an empty phenotype.
5. seqkit + skani + qc_summary.py on the 12 genomes (direct run and through Nextflow, with identical results):
   - seqkit 2.14.0: contigs 22–148, length 1,954,198–2,213,393 bp, GC 39.45–39.79%. N bases: 0 in 8 genomes, 593 at most.
   - skani 0.4.0 vs *S. pneumoniae* type strain GCF_001457635.1: ANI 98.46–98.92, query AF 84.86–94.73.
     Negative control vs *S. pseudopneumoniae* type strain GCA_000257825.1: ANI 94.39–94.71, so all 12 fail `skani_species`.
   - `checkm2_mode=none` with full candidates: 4 pass (all with reported CheckM), 8 fail `no_checkm` (the `unassessed`
     genomes). Species medians from 18,981 candidates: length 2,084,233 bp, GC 39.61. length_ratio 0.9376–1.062,
     gc_delta −0.16 to +0.18.
   - `checkm2_mode=missing --write-checkm2-todo`: 8/12 need CheckM2. `all`: 12/12. `none`: 0/12.
   - Missing mode with every genome reported (4-genome manifest `tests/data/fetch/genome_manifest_reported4.tsv`):
     todo empty, all 4 `checkm_source=reported`, 4 pass.
   - Accession mode (metadata only): tiers recomputed from metadata agree with discovery (4 high/medium_high, 8 unassessed).
     Species reference fell back to the 12 downloaded genomes. With `--min-species-n 20` no reference exists and the
     length/GC checks are not applied.
6. Nextflow (26.10.7, `NXF_SYNTAX_PARSER=v2`):
   - `nextflow lint modules/discover.nf modules/qc.nf modules/fetch.nf tests/retrieval/main.nf` → 4 files, no errors.
   - Stub, default (`checkm2_mode=missing`): `nextflow run tests/retrieval/main.nf -stub --outdir <dir>` → exit 0. 10 tasks:
     DISCOVER, FETCH_RESOLVE/PREPARE/DOWNLOAD x2/MERGE/METADATA, QC_CHECKM2_TODO, SEQKIT_STATS, QC_SUMMARY. The stub metadata
     gives CheckM to every genome, so the todo list was empty and no CheckM2 task ran.
   - Stub, `--checkm2_mode all --skani_reference ref.fa --qc_batch_size 2` → exit 0. Tasks run: CHECKM2_DATABASE 1,
     CHECKM2_PREDICT 3, SEQKIT_STATS 3, SKANI_DIST 3, QC_SUMMARY 1. qc_summary shows `checkm_source=checkm2` for all 5.
   - Real QC (not stub) on the 12 genomes:
     `--qc_only true --manifest tests/data/fetch/genome_manifest.tsv --candidates <full candidates> --metadata
     tests/data/metadata/metadata.tsv --checkm2_mode none --skani_reference tests/data/reference/GCF_001457635.1.fna.gz
     --qc_batch_size 5` → 3 SEQKIT_STATS + 3 SKANI_DIST + QC_SUMMARY. 4 pass / 8 fail (`no_checkm`).
     The same with `--checkm2_mode missing` on the 4 genomes with reported CheckM → QC_CHECKM2_TODO, no CheckM2 task, 4 pass.
   - Local run settings: `NXF_HOME=/tmp/nxfhome` (the sandbox blocks `~/.nextflow`), `JAVA_HOME=<nextflow env>/lib/jvm`, and
     seqkit/skani from the `retrieval-qc` conda env on PATH.

## Not tested
- CheckM2 itself was not run: its ~3 GB DIAMOND database was not downloaded locally. CheckM2 merging is covered by unit tests on
  synthetic reports and by the stub run.
- Nextflow `-profile conda/singularity` resolution for SKANI_DIST was not exercised. Tools came from a local conda env on PATH.

## Test data left for other tracks (`tests/data/`)
- `genomes/` — 12 *S. pneumoniae* `<accession>.fna.gz` (NCBI, gzipped).
- `discover/` — `candidates.tsv` (the 12 selected rows), `candidates_full.tsv.gz` (all 87,385 candidates),
  `selected_accessions.txt`, `discover_summary.txt`, `discover_provenance.json`.
- `discover_pseudopneumoniae/` — the full live discovery output for *S. pseudopneumoniae*.
- `fetch/` — `resolution.tsv`, `genome_manifest.tsv` (absolute `fna_path` on this Mac), `genome_manifest_reported4.tsv`,
  fetch_genomes store files.
- `metadata/` — `metadata.tsv`, `bvbrc_amr_phenotypes.tsv`, `phenotypes_collapsed.tsv`, `biosample_attributes.tsv`.
- `qc/` — qc_summary/qc_pass/species_summary/qc_report from the real `checkm2_mode=none` + skani run (4 pass).
- `reference/GCF_001457635.1.fna.gz` — *S. pneumoniae* type strain NCTC 7465 (skani reference).
