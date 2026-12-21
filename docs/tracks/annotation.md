# Annotation track: AMRFinderPlus, RGI, geNomad, collation

Implements `docs/CONTRACT.md` directories `amrfinder/`, `rgi/`, `genomad/`, `mge_amr/` and `compare/`.

Files owned and written by this track:

| File | Purpose |
|---|---|
| `modules/amrfinder.nf` | `AMRFINDER_UPDATE`, `AMRFINDER_ORGANISM` |
| `modules/rgi.nf` | `CARD_DOWNLOAD`, `RGI_DB`, `RGI_MAIN` |
| `modules/genomad.nf` | `GENOMAD_DB`, `GENOMAD` |
| `modules/collate.nf` | `COLLATE_AMRFINDER`, `COLLATE_RGI`, `COLLATE_GENOMAD`, `AMR_LOCATIONS`, `COMPARE_TOOLS` and the `ANNOTATION` subworkflow that wires everything |
| `bin/amrlib.py` | shared helpers (TSV I/O, gene keys, class mapping, intrinsic lookup, matrices, kappa); standard library only |
| `bin/collate_amrfinder.py`, `bin/collate_rgi.py`, `bin/collate_genomad.py`, `bin/amr_locations.py`, `bin/compare_tools.py` | collation scripts (argparse `--help`, docstring with inputs and outputs, standard library only) |
| `assets/drug_class_map.tsv` | tool class strings → harmonised classes (`tool, field, token, drug_class, note`) |
| `assets/gene_aliases.tsv` | tool names → shared `gene_key` (`tool, pattern, gene_key, note`; regex full match, first match wins) |
| `assets/intrinsic_genes.tsv` | intrinsic genes (`species, tool, gene_regex, note`) |
| `tests/annotation/` | `test_annotation.nf`, `test.config`, `real.config`, `qc_pass_test.tsv`, `check_contract.py`, `logs/` |
| `tests/data/annotation_example/` | CONTRACT-format outputs of the real 3-genome run, for the plotting and integration tracks |

## Integration: one call from main.nf

```groovy
include { ANNOTATION } from './modules/collate'
...
ANNOTATION(ch_pass, QC_SUMMARY.out.pass)   // ch_pass: tuple([id, species, skey], fna.gz); qc_pass.tsv channel
// emits: amrfinder_hits, amrfinder_presence, amrfinder_class_presence, amrfinder_summary,
//        rgi_hits, rgi_presence, rgi_class_presence, rgi_summary, genomad_elements, genomad_summary,
//        amr_locations, gene_concordance, class_concordance, discordant_calls
```
`ANNOTATION` makes deterministic batches: per species, genomes sorted by accession, then `params.annot_batch_size` genomes per task, so `-resume` hashes are stable.
It builds databases only when the matching `*_db` param is null.
It runs `AMR_LOCATIONS` when both AMRFinderPlus and geNomad are on, and `COMPARE_TOOLS` when both AMRFinderPlus and RGI are on.
Assets are read from `${moduleDir}/../assets`, so the subworkflow works from main.nf and from `tests/`.

Changes required in files owned by the integration track:
- **main.nf:** remove the old block 3b (`AMRFINDER_ORGANISM` + `collectFile` into `amrfinderplus_organism/`) and call `ANNOTATION` instead. Replace `params.run_amrfinder_organism` with `params.run_amrfinder` and `params.amrfinder_batch_size` with `params.annot_batch_size`.
- **nextflow.config:** add the CONTRACT params listed below. `publish_mode` and `internet_executor` already exist.
- **conf/base.config:** add the software entries from the table below. The existing `AMRFINDER_.*` entry stays.

## Processes

Resources are label-based (conf/base.config). The test column gives what was observed on the local test (macOS arm64, 10 cores). Peak RSS is not reported by the sandboxed macOS executor.

| Process | Label | input: | output: (emit) | Params read | Observed (test) |
|---|---|---|---|---|---|
| `AMRFINDER_UPDATE` | internet, process_single | none | `path 'amrfinder_db'` (**db**) | none | 31 s download (run outside Nextflow) |
| `AMRFINDER_ORGANISM` | process_low | `tuple val(meta), path(genomes, stageAs: 'genomes/*')`; `path db` | `path 'amrfinder_*.tar'` (**tsv**: batch archive of `<sample>.amrfinder.tsv`); `path 'organism_used.tsv'` (**organism**); `path 'amrfinder_status.tsv'` (**status**); `path 'amrfinder_version.txt'` (**version**) | amrfinder_plus | 11 s for 2 pneumococci; 2 min 16 s for 1 K. pneumoniae (4 cpus) |
| `CARD_DOWNLOAD` | internet, process_single | none | `path "card-data-${card_version}.tar.bz2"` (**card**) | card_version | stub only; the same URL was fetched with curl for v4.0.2 |
| `RGI_DB` | process_low | `path card, stageAs: 'card_input/*'` (card.json or CARD tarball) | `path 'card_db'` (**db**: localDB/, card.json, card_version.txt); `path 'card_db/card_version.txt'` (**version**) | card_version (log only) | 17.7 s; localDB 44 MB |
| `RGI_MAIN` | process_low | `tuple val(meta), path(genomes, stageAs: 'genomes/*')`; `path db` | `path 'rgi_*.tar'` (**txt**: batch archive of `<sample>.rgi.txt.gz`); `path 'rgi_status.tsv'` (**status**); `path 'rgi_version.txt'` (**version**) | rgi_low_quality, rgi_include_loose, rgi_include_nudge | 36.6 s for 2 pneumococci; 47.7 s for K. pneumoniae (4 cpus) |
| `GENOMAD_DB` | internet, process_single | none | `path 'genomad_db'` (**db**) | none | stub only (the existing v1.9 DB was used) |
| `GENOMAD` | process_medium | `tuple val(meta), path(genomes, stageAs: 'genomes/*')`; `path db` | `path 'genomad_*.tar'` (**results**: batch archive of `<sample>/<sample>_summary/`); `path 'genomad_status.tsv'` (**status**); `path 'genomad_version.txt'` (**version**) | genomad_splits, genomad_mode | 3 min 11 s for 2 pneumococci; 3 min 19 s for K. pneumoniae (8 cpus). Earlier HPC test: 3.6 GB peak RSS, 8 threads, `--splits 8` |
| `COLLATE_AMRFINDER` | process_single | `path tsvs, stageAs: 'per_genome/*'`; `path organism, stageAs: 'organism/org*.tsv'`; `path versions, stageAs: 'versions/v*.txt'`; `path samples`; `path class_map`; `path aliases`; `path intrinsic` | **hits**, **presence**, **class_presence**, **summary**, **organism**, **version** | none | 0.3 s for 3 genomes; about 2 s for 8,355 genomes (CLI) |
| `COLLATE_RGI` | process_single | `path txts, stageAs: 'per_genome/*'`; `path versions, stageAs: 'versions/v*.txt'`; `path samples`; `path db`; class_map, aliases, intrinsic | **hits**, **presence**, **class_presence**, **summary**, **report**, **version** | species, rgi_min_identity, rgi_min_coverage, rgi_variant_genus | 0.5 s for 3 genomes; 2.8 s for 8,355 genomes (CLI) |
| `COLLATE_GENOMAD` | process_single | `path results, stageAs: 'per_genome/*'`; `path status, stageAs: 'status/s*.tsv'`; `path versions`; `path samples` | **elements**, **summary**, **version** | none | 0.2 s |
| `AMR_LOCATIONS` | process_single | `path amrfinder_hits`; `path rgi_hits` (or `[]`); `path elements`; `path genomad_summary` | `path 'amr_locations.tsv'` (**locations**) | none | <0.1 s |
| `COMPARE_TOOLS` | process_single | `path amrfinder_hits`; `path rgi_hits`; `path amrfinder_presence`; `path rgi_presence` | **gene**, **class_concordance**, **discordant** | none | <0.1 s |

All tool processes write `<tool>_status.tsv` (`sample, status (ok|failed), message`). A genome that fails is recorded there and the batch continues (tested; see below).
`publishDir` follows the CONTRACT layout (one archive per batch, not one file per genome; `publish_raw: false`
skips them):
- `amrfinder/raw/amrfinder_<species_key>_b<NNNNN>.tar` (members `<sample>.amrfinder.tsv`)
- `rgi/raw/rgi_<species_key>_b<NNNNN>.tar` (members `<sample>.rgi.txt.gz`)
- `genomad/raw/genomad_<species_key>_b<NNNNN>.tar` (members `<sample>/<sample>_summary/…`, `.fna`/`.faa` gzipped)
- `databases/` for the built databases
- collated tables in `amrfinder/`, `rgi/`, `genomad/`, `mge_amr/` and `compare/`

The collation processes stage the archives as `per_genome/*.tar`; `bin/amrlib.py` (`list_files`, `list_tree`,
`open_text`) reads their members in place, and gives the same tables as loose per-genome files
(`tests/retrieval/test_batch_archives.py`).

`GENOMAD` additionally writes `<sample>_contigs.tsv` (`contig, length, description`) inside the summary directory. It carries the FASTA headers used for `replicon` and the contig lengths used for whole-contig `end`.

### Params read (all in CONTRACT)
`annot_batch_size, species, run_amrfinder, amrfinder_db, amrfinder_plus, run_rgi, card_db, card_version, rgi_low_quality,
rgi_include_loose, rgi_include_nudge, rgi_min_identity, rgi_min_coverage, rgi_variant_genus, run_genomad, genomad_db,
genomad_splits, genomad_mode` plus the existing `outdir, publish_mode`.

### Software (for conf/base.config)
| Processes | conda | container |
|---|---|---|
| `AMRFINDER_.*` | `bioconda::ncbi-amrfinderplus=4.2.7` | `quay.io/biocontainers/ncbi-amrfinderplus:4.2.7--hf69ffd2_0` (existing entry) |
| `CARD_DOWNLOAD\|RGI_.*` | `bioconda::rgi=6.0.8` | `quay.io/biocontainers/rgi:6.0.8--pyh05cac1d_0` |
| `GENOMAD.*` | `bioconda::genomad=1.13.0` | `quay.io/biocontainers/genomad:1.13.0--pyhdfd78af_0` |
| `COLLATE_.*\|AMR_LOCATIONS\|COMPARE_TOOLS` | `conda-forge::python=3.11` | `docker.io/library/python:3.11-slim` (scripts use only the standard library) |

The rgi and genomad tags are the noarch bioconda builds that were installed and tested locally (`rgi-6.0.8-pyh05cac1d_0`, `genomad-1.13.0-pyhdfd78af_0`). The containers themselves were not pulled here.
`CARD_DOWNLOAD` needs `curl`, which the rgi image is expected to include. `RGI_DB` uses `python3` and `tar` from the rgi environment.

## Collation rules

Ambiguities left open by CONTRACT were resolved as follows:

- **`filter_reason`** holds the first failing rule.
  - AMRFinderPlus order: `not_amr_type` (STRESS/VIRULENCE rows from `--plus`) → `partial_method` (Method `PARTIAL`/`INTERNAL_STOP`; `PARTIAL_CONTIG_END` is kept because genes split at draft-contig ends are usually real) → `identity`/`coverage` (thresholds default 0: AMRFinderPlus curated cut-offs) → `intrinsic` → `plus_scope`.
  - RGI order: `loose` → `variant_other_genus` → `identity`/`coverage` (protein homolog models only, `rgi_min_identity`/`rgi_min_coverage`) → `intrinsic`.
- **Variant models:** RGI protein variant, overexpression, knockout and rRNA models are kept only if the target genus occurs in the CARD model name (`Best_Hit_ARO`) or in the model organism from `card.json`. `rgi_variant_genus = 'auto'` takes the genus of each genome's species (qc_pass `species`, else `params.species`). `'none'` disables the rule.
- **Loose hits** are always kept in `rgi_hits.tsv` with `passes_filter=false` (`rgi_include_loose` only changes what RGI reports). `collate_rgi.py --keep-loose` exists but is not wired to a param.
- **`mechanism`**: AMRFinderPlus Subtype `POINT*` → `point`, otherwise `gene`. RGI homolog → `gene`; variant, overexpression and knockout → `point`; rRNA → `rrna`.
- **`scope`** is `intrinsic` when `assets/intrinsic_genes.tsv` matches. Matching is a case-insensitive full match; a row applies to the exact species, its genus, or `*`. Otherwise `scope` is `plus` (AMRFinderPlus Scope plus) or `core`.
- **`tool_class`**: AMRFinderPlus `Class|Subclass` (just `Class` when they are equal); RGI `Drug Class` verbatim.
- **`drug_class`** comes from `assets/drug_class_map.tsv`:
  - Fields: AMRFinderPlus `class` and `subclass` (split on `/`); RGI `class` and `antibiotic` (split on `;`) and `gene` (whole model name).
  - Carbapenem and cephalosporin subclasses are also tagged `beta-lactam`.
  - An unknown class token becomes `other`, with a warning in the log. `other` is dropped when a specific class is also present.
  - RGI hits whose mechanism is `antibiotic efflux` and that map to ≥3 classes become `efflux-multidrug`.
  - CARD's broad `peptide antibiotic` and `nonribosomal peptide antibiotics` are ignored, so vanY is not called colistin; colistin comes from the RGI `Antibiotic` column instead.
  - SAT-n (CARD class "nucleoside antibiotic") maps to `streptothricin` via the gene field.
- **`gene_key`**:
  1. Point suffixes are removed (`parC_S79F` → `parC`).
  2. For CARD variant names, the organism prefix and the "conferring …/with mutation …" tail are removed ('Streptococcus pneumoniae parC conferring …' → `parC`).
  3. The first matching alias is applied, then the result is lower-cased and reduced to alphanumerics.
  - Aliases include `mef(E)`/`mef(A)`→`mefa`, CARD `mel`→`msrd`, 'Streptococcus suis chloramphenicol acetyltransferase'→`cata`, `Erm(X)`, `APH/AAC/ANT(...)`, `SAT-n`, `lnuX`, `vanY gene in vanB cluster`→`vanyb`, CARD β-lactamase alleles get NCBI's `bla` prefix (`KPC-14`→`blakpc14`), and `MCR-n.m`/`mcr-n.m`→`mcrn`.
  - Family-level keys are used for `aac(6')-Ib` (separate from `-cr`), `aadA`, `dfrA` and `dfrB`.
  - Presence matrices always use the tool's own `gene` name, so allele detail is not lost.
- **Genome summaries**: `n_classes` counts the listed harmonised labels. `multidrug_3plus` counts groups instead of labels: MLS = 1, beta-lactam/carbapenem/cephalosporin = 1, and `efflux-multidrug` is not counted. In a species with an AMRrules ruleset it also drops AMRFinderPlus calls that every matched rule calls susceptible, so the two columns answer different questions: `classes` says which classes a gene was found for, `multidrug_3plus` which classes the genome is predicted resistant to (docs/MARKERS.md).
- **Class presence matrices** always contain all 24 harmonised classes in CONTRACT order. Gene presence columns contain every gene with ≥1 passing hit. Rows cover every genome in qc_pass, including genomes whose tool run failed (see open issues).
- **Coordinates** are written as start ≤ end. RGI reports minus-strand rRNA hits as end..start; these are swapped, and `strand` keeps the orientation.
- **geNomad elements:**
  - Plasmids and virus contigs cover 1..contig length. Proviruses take their range from `coordinates`.
  - Multi-value cells become `;`-lists, and empty taxonomy ranks are dropped.
  - `replicon` comes from the FASTA description: `plasmid <name>` gives `<name>`, `chromosome` or 'complete genome' gives `chromosome`.
  - A conjugative plasmid has a ConjScan relaxase (`MOB*`) plus ≥1 mating-pair-formation gene. A plasmid with MOB only is mobilisable and is not counted.
- **amr_locations**:
  - Rule order is provirus overlap → whole-contig plasmid/virus → chromosome, matching `mobile/analysis/plot_mobile_elements.R`.
  - Genomes without an `ok` geNomad status are skipped, because "no element" would otherwise read as chromosome.
  - Passing RGI hits are included and tagged `tool = RGI`.
- **compare/**:
  - The genome set is the samples present in both presence matrices.
  - Kappa is empty when undefined.
  - `discordant_calls.tsv` has one row per hit of the calling tool for every (sample, gene_key) found by only one tool.

## Tests (all run on 2026-12-03; exact commands and observed results)

Environment: the local conda envs `amrfinder` (AMRFinderPlus 4.2.7, DB 2026-10-29.1), `rgi` (RGI 6.0.8, DIAMOND 2.2.9), `genomad` (geNomad 1.13.0 with the existing DB v1.9 at `mobile/genomad_db`) and `nextflow` (26.10.7).
Nextflow needs `JAVA_HOME=<nextflow env>/lib/jvm`, and in this sandbox also `NXF_HOME=/tmp/nxf_home NXF_OFFLINE=true NXF_SYNTAX_PARSER=v2`. `test.config` puts each env's `bin/` and the repo `bin/` on `PATH` per process via `beforeScript`; override the env location with `ENV_ROOT`.

Inputs (in `tests/annotation/work/`):
- `genomes/GCA_001122245.1.fna.gz` and `genomes/GCA_000762485.1.fna.gz` (S. pneumoniae drafts, 56 contigs each), downloaded from the NCBI Datasets v2 REST API with curl. The `datasets` CLI failed TLS verification in the sandbox.
- `genomes/GCF_009025895.1.fna.gz`: K. pneumoniae BK13048, 8 sequences, gzip of `mobile/GCF_009025895.1_ASM902589v1_genomic.fna`.
- `db/broadstreet-v4.0.2.tar.bz2` from `https://card.mcmaster.ca/download/0/broadstreet-v4.0.2.tar.bz2`; `card.json` `_version` = 4.0.2.
- `db/amrfinder_db` from `amrfinder_update -d db/amrfinder_db`.

1. **Stub run, all 15 processes**:
   ```
   cd tests/annotation && nextflow run test_annotation.nf -c test.config -stub -w nf_work_stub --outdir results_stub
   ```
   Exit 0. All processes ran, including the three database builders. The collation scripts run for real on the stub outputs, and `check_contract.py results_stub` reports 0 failed tables. Log: `logs/stub_run.log`.
2. **Real run, 3 genomes, all tools**:
   ```
   nextflow run test_annotation.nf -c test.config -c real.config -w nf_work_real --outdir results_real
   ```
   Exit 0 after 8 min 49 s. All 12 tasks completed (`logs/real_run_first.log`). After the asset fixes, the run was resumed and the collation tasks re-ran (`logs/real_run_resume.log`).
   - **AMRFinderPlus**: `--organism Streptococcus_pneumoniae` and `Klebsiella_pneumoniae` were auto-selected. 33 hits; 25 pass, in 2 genomes.
     - GCA_001122245.1: tet(M), msr(D) and mef(A) on CMMX01000010.1, plus pbp2b (E476G, T446A) and pbp2x (I371T, L546V, N514H, N605T); MDR = true.
     - GCA_000762485.1: no passing hit (pmrA is intrinsic).
     - GCF_009025895.1: blaKPC-14, dfrA, sul2, aac(6')-Ib', aadA1, blaOXA-9, blaTEM-1, aph(6)-Id, aph(3'')-Ib, gyrA_S83F/D87N, parC_E84K, nfsB_K9Ter. blaSHV-1, oqxA, oqxB32 and fosA are flagged intrinsic; emrD fails as plus_scope; fieF fails as not_amr_type.
   - **RGI** (CARD 4.0.2): 53 raw hits (Perfect 8, Strict 45); 11 pass.
     - Filtered out: 10 `variant_other_genus` (incl. 2× *M. tuberculosis* rpoC, *Salmonella* gyrA, *H. influenzae* PBP3), 7 `identity` (incl. 2× vanY-B), 25 `intrinsic` (patA/patB/pmrA/RlmA(II) in pneumococci; KP chromosomal genes).
   - **geNomad**:
     - GCF_009025895.1: 6 plasmids, 5 proviruses and 1 virus contig (NZ_CP045018.1, replicon pBK13048-3). 1 conjugative plasmid (NZ_CP045017.1, MOBP1 + I-type MPF).
     - GCA_001122245.1: 3 plasmid contigs + 1 provirus.
     - GCA_000762485.1: 2 plasmid contigs + 1 provirus.
     - 19 elements in total.
   - **amr_locations**: 36 located hits (AMRFinderPlus: 12 chromosome, 13 plasmid; RGI: 11 plasmid). blaKPC-14 (both tools) lies on NZ_CP045022.1, whose replicon label is pBK13048-KPC14.
   - **compare**: 17 gene keys and 11 classes; 14 discordant hits. GCA_001122245.1 shows the known discordance: AMRFinderPlus mef(A)+msr(D) with no RGI mef/msr hit.
3. **Contract check of every table**:
   ```
   python3 tests/annotation/check_contract.py tests/annotation/results_real --require <14 table names>
   ```
   All 14 tables OK. The same check on `tests/data/annotation_example` (15 tables incl. qc/qc_pass.tsv) also reports 0 failed.
4. **Standalone CLI**: each collation script was run directly on `results_real/*/per_genome` into `work/direct_collate`. All 14 outputs plus `rgi_filter_report.txt` are byte-identical to the Nextflow outputs, and every script's `--help` works.
5. **Failure tolerance**:
   ```
   nextflow run test_annotation.nf -c test.config -c real.config --test_qc_pass qc_pass_failtest.tsv --test_genome_dir work/genomes_fail
   ```
   One real genome is batched with a gzipped non-FASTA file (GCA_999999999.1). Exit 0. AMRFinderPlus, RGI and geNomad each record `GCA_999999999.1 failed` in their status file, while GCA_000762485.1 is `ok`. `genomad_genome_summary.tsv` gives status `failed` for the bad genome, and all 14 tables pass the checker. Log: `logs/failure_tolerance_run.log`.
6. **Scale test of the collation logic on the existing pneumococcal results (8,355 genomes)**:
   - Inputs: RGI from `CARD/results/*.rgi.txt`. AMRFinderPlus from `CARD/analysis_amrfinder/hits_filtered.tsv`, split into per-genome files. That source holds AMR-type rows only, so STRESS/VIRULENCE rows were not available.
   - `collate_rgi.py`: 53,398 raw hits; 5,036 pass, in 3,289 genomes. Removed: 8,348 `variant_other_genus` (8,347 *M. tuberculosis* rpoC + 1 *C. difficile* 23S), 8,379 `identity` (8,369 vanY-M/vanY-B, 7 vanT-G …), 76 `coverage`, 31,559 `intrinsic`.
   - `collate_amrfinder.py`: 38,728 hits; 30,366 pass, in 4,915 genomes.
   - `compare_tools.py` (8,355 genomes, gene level):
     - mef key: n_both 3, RGI only 190, AMRFinderPlus only 1,149 (kappa −0.04)
     - msr(D)/mel: both 40, AMRFinderPlus only 1,110
     - tet(M) kappa 0.998; erm(B) 0.996; catA/S. suis CAT 0.997; parC 1.0; SAT-4/sat4 1.0
     - pbp2b/pbp2x/pbp1a: AMRFinderPlus only (CARD has no pneumococcal PBP models). Class level: beta-lactam kappa 0.001; macrolide kappa 0.645.
   - All 11 tables pass `check_contract.py`.

## Known caveats (kept visible, not filtered)
- **mef discordance in pneumococci:** RGI mef(E) (Perfect) in 193 genomes vs AMRFinderPlus mef(A)+msr(D) in about 1,110–1,150 genomes, with almost no overlap. It appears as `mefa`/`msrd` rows in `gene_concordance.tsv` and in `discordant_calls.tsv`.
- **No pneumococcal PBP models in CARD**, so beta-lactam concordance for S. pneumoniae is near zero by construction.
- **ICE contigs called plasmid:** geNomad calls the pneumococcal Tn916/Tn2009-like ICE contig (tet(M)/mef(A)/msr(D), CMMX01000010.1, score 0.98) a plasmid. On draft genomes, `location = plasmid` therefore means a plasmid-like mobile contig, not necessarily an autonomous plasmid.
- **Genus restriction can drop valid variant models:** in K. pneumoniae, RGI's best hits for gyrA/parC are *Salmonella*/*E. coli* models. They are dropped as `variant_other_genus`, so quinolone resistance in KP is AMRFinderPlus-only. Set `rgi_variant_genus` to `none` or a different genus if needed.
- **KPC-14 class differs between tools:** AMRFinderPlus classes it as BETA-LACTAM|CEPHALOSPORIN; CARD lists carbapenem. This is a real database difference and is reported in class concordance.
