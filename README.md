# bacterial-amr-genomes (Nextflow dsl2)

[![CI](https://github.com/vargasrichards/amr-pipeline/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/vargasrichards/amr-pipeline/actions/workflows/ci.yml) [![Project Status: WIP – Initial development is in progress, but there has not yet been a stable, usable release suitable for the public.](https://www.repostatus.org/badges/latest/wip.svg)](https://www.repostatus.org/#wip)

For one bacterial species, this pipeline:
1. finds every public assembly in **NCBI Datasets** and **BV-BRC** and assigns quality tiers from the metrics each source reports;
2. downloads the high and medium-high quality assemblies;
3. runs **fast QC**;
4. annotates each passing genome with **AMRFinderPlus** (`--organism`, point mutations), **RGI** (CARD, filters adapted to
   assemblies) and **geNomad** (looks for plasmids, proviruses, viruses);
5. finds which AMR genes sit on mobile elements, compares RGI with AMRFinderPlus, and draws report figures with a
   modular R library;
6. optionally places genomes in lineages (PopPUNK), finds recombination within lineages (SKA2 + Gubbins) and scans the
   pangenome for co-selected and epistatic loci with **PAN-GWES**.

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
              -> MGE_SEQUENCES -> VCLUST (plasmid PTUs, virus/provirus vOTUs) -> MGE_CLUSTER_SUMMARY (+ length bins)
  REPORT      assets/amrplots (R): QC, AMR prevalence, RGI vs AMRFinderPlus, MGE, maps, trends, phenotypes
  optional    nf-core/funcscan | PopPUNK -> SKA2 -> Gubbins   (off by default)
              PAN-GWES per species: Cuttlefish -> gfa_parser -> SpydrPick -> unitig_distance -> GWES plot
```

## Workflow diagram
Process-level DAG generated from the code (`bash docs/make_dag.sh`). It comes from Nextflow's
`-preview -with-dag` output and is checked in CI, so it always matches `main.nf`.
Optional branches (funcscan, PopPUNK, Gubbins, PAN-GWES) are shown but are off by default.

<!-- dag:start -->
```mermaid
flowchart TB
    p0(["BACTDATE"])
    p1(["CF2_BUILD"])
    p2(["CF2_SUMMARY"])
    p3(["CLONALFRAME2"])
    p4(["COLLATE_CF2_PARAMS"])
    p5(["COLLATE_CLUSTER_STATS"])
    p6(["COLLATE_DATING"])
    p7(["COLLATE_NE"])
    p8(["COLLATE_NODE_DATES"])
    p9(["COLLATE_PHYLO_CLUSTERS"])
    p10(["COLLATE_STRUCTURE"])
    p11(["COLLATE_STRUCTURE_SUMMARY"])
    p12(["COLLATE_SUPPORT"])
    p13(["COLLATE_TRANSITIONS"])
    p14(["CUTTLEFISH"])
    p15(["DISCOVER"])
    p16(["FETCH_DOWNLOAD"])
    p17(["FETCH_MERGE"])
    p18(["FETCH_METADATA"])
    p19(["FETCH_PREPARE"])
    p20(["FETCH_RESOLVE"])
    p21(["FUNCSCAN"])
    p22(["GFA_PARSER"])
    p23(["GUBBINS"])
    p24(["MAKE_CLUSTERS"])
    p25(["PANGWES_BUILD"])
    p26(["PANGWES_PAIRS"])
    p27(["PANGWES_PLOT"])
    p28(["PANGWES_WEIGHTS"])
    p29(["PHYLOAMR"])
    p30(["PHYLOAMR_LIB"])
    p31(["PHYLOAMR_TRAITS"])
    p32(["PHYLO_ALIGN"])
    p33(["PHYLO_SUBSAMPLE"])
    p34(["POPPUNK_ASSIGN"])
    p35(["POPPUNK_DB"])
    p36(["POPPUNK_DENOVO"])
    p37(["REPORT"])
    p38(["SKA_ALIGN"])
    p39(["SKYGRID"])
    p40(["SPYDRPICK"])
    p41(["TREE_STRUCTURE"])
    p42(["UNITIG_DISTANCE"])
    subgraph ANNOTATION
    p43(["AMRFINDER_ORGANISM"])
    p44(["AMRFINDER_UPDATE"])
    p45(["AMRRULES"])
    p46(["AMRRULES_DB"])
    p47(["AMR_LOCATIONS"])
    p48(["CARD_DOWNLOAD"])
    p49(["COLLATE_AMRFINDER"])
    p50(["COLLATE_GENOMAD"])
    p51(["COLLATE_RGI"])
    p52(["COLLATE_SPN_PBP"])
    p53(["COMPARE_TOOLS"])
    p54(["GENOMAD"])
    p55(["GENOMAD_DB"])
    p56(["MGE_CLUSTER_SUMMARY"])
    p57(["MGE_SEQUENCES"])
    p58(["RGI_DB"])
    p59(["RGI_MAIN"])
    p60(["SPN_PBP"])
    p61(["SPN_PBP_DB"])
    p62(["VCLUST"])
    end
    subgraph GENOME_QC
    p63(["CHECKM2_DATABASE"])
    p64(["CHECKM2_PREDICT"])
    p65(["QC_CHECKM2_TODO"])
    p66(["QC_SUMMARY"])
    p67(["SEQKIT_STATS"])
    p68(["SKANI_DIST"])
    end
    p0 --> p37
    p0 --> p39
    p0 --> p41
    p0 --> p6
    p0 --> p8
    p1 --> p3
    p10 --> p37
    p11 --> p37
    p12 --> p37
    p13 --> p37
    p14 --> p22
    p15 --> p20
    p15 --> p33
    p15 --> p37
    p15 --> p65
    p15 --> p66
    p16 --> p17
    p17 --> p14
    p17 --> p21
    p17 --> p32
    p17 --> p34
    p17 --> p35
    p17 --> p36
    p17 --> p38
    p17 --> p43
    p17 --> p54
    p17 --> p59
    p17 --> p60
    p17 --> p61
    p17 --> p64
    p17 --> p65
    p17 --> p66
    p17 --> p67
    p17 --> p68
    p18 --> p0
    p18 --> p31
    p18 --> p37
    p18 --> p65
    p18 --> p66
    p19 --> p16
    p19 --> p17
    p2 --> p0
    p2 --> p12
    p2 --> p29
    p2 --> p37
    p2 --> p4
    p20 --> p17
    p20 --> p18
    p20 --> p19
    p22 --> p26
    p22 --> p28
    p22 --> p40
    p22 --> p42
    p23 --> p37
    p24 --> p28
    p24 --> p33
    p24 --> p37
    p24 --> p38
    p25 --> p22
    p25 --> p27
    p25 --> p42
    p28 --> p40
    p29 --> p13
    p29 --> p5
    p29 --> p9
    p3 --> p2
    p30 --> p0
    p30 --> p29
    p30 --> p39
    p30 --> p41
    p31 --> p29
    p31 --> p37
    p32 --> p0
    p32 --> p3
    p33 --> p32
    p34 --> p24
    p35 --> p34
    p36 --> p24
    p38 --> p23
    p39 --> p7
    p4 --> p37
    p40 --> p42
    p41 --> p10
    p41 --> p11
    p42 --> p26
    p42 --> p27
    p43 --> p45
    p43 --> p49
    p44 --> p43
    p44 --> p46
    p45 --> p31
    p45 --> p37
    p45 --> p49
    p46 --> p45
    p47 --> p37
    p47 --> p56
    p48 --> p58
    p49 --> p31
    p49 --> p37
    p49 --> p47
    p49 --> p53
    p5 --> p37
    p50 --> p37
    p50 --> p47
    p50 --> p56
    p50 --> p57
    p51 --> p31
    p51 --> p37
    p51 --> p47
    p51 --> p53
    p52 --> p31
    p52 --> p37
    p53 --> p37
    p54 --> p50
    p54 --> p57
    p55 --> p54
    p56 --> p37
    p57 --> p56
    p57 --> p62
    p58 --> p51
    p58 --> p59
    p59 --> p51
    p6 --> p37
    p60 --> p52
    p61 --> p52
    p61 --> p60
    p62 --> p56
    p63 --> p64
    p64 --> p66
    p65 --> p63
    p65 --> p64
    p66 --> p14
    p66 --> p21
    p66 --> p24
    p66 --> p31
    p66 --> p32
    p66 --> p34
    p66 --> p35
    p66 --> p36
    p66 --> p37
    p66 --> p38
    p66 --> p43
    p66 --> p49
    p66 --> p50
    p66 --> p51
    p66 --> p54
    p66 --> p59
    p66 --> p60
    p66 --> p61
    p67 --> p66
    p68 --> p66
    p7 --> p37
    p8 --> p37
    p9 --> p37
```
<!-- dag:end -->

## Design choices
- **Quality is decided before download.** `DISCOVER` reads the CheckM completeness/contamination, contig count, N50,
  assembly level, the NCBI ANI taxonomy check and the atypical/MAG flags that NCBI and BV-BRC already report. It assigns
  each assembly one tier: `high`, `medium_high`, `low`, `unassessed` or `excluded` (rules in CONTRACT). Only the
  selected tiers are downloaded.
- **Fast QC.** After download, every genome gets seqkit statistics plus species-relative length and GC checks, which take
  seconds per batch of 250. A skani ANI check against the species
  reference confirms the species (on by default for *S. pneumoniae*; other species need `skani_reference`).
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
- **PAN-GWES** (`run_pangwes: true`) follows the upstream pipeline
  ([examples/README.md](https://github.com/jurikuronen/PANGWES/blob/main/examples/README.md#running-the-pan-gwes-pipeline))
  once per species with at least `pangwes_min_genomes` (50) QC-pass genomes. See the PAN-GWES section below.
- **Batching** keeps a run to about 10^3 scheduler jobs rather than 10^5:
  - QC uses `qc_batch_size` genomes per job (default 250); annotation uses `annot_batch_size` (default 50).
  - Downloads go to a persistent `genome_store` and resume per shard.

## Running on the HPC
Two clusters have ready-made profiles and launch scripts; other SLURM or SGE clusters can use `slurm` or `sge`.

| cluster | scheduler | profile | head job | params template |
|---|---|---|---|---|
| LSHTM HPC | SLURM | `lshtm` (= `slurm`) | `sbatch run_pipeline.sbatch` | `params.hpc.yaml` |
| UCL Computer Science HPC | SGE | `ucl_cs` | `bash run.sh` on `askey` | `params.ucl_cs.yaml` |

Executor settings live in `conf/clusters/` (`slurm.config`, `sge.config`, `ucl_cs.config`).

### LSHTM (SLURM)
```bash
# once, on the login node (internet)
conda create -n nextflow -c conda-forge -c bioconda 'nextflow>=25.10.4' openjdk=17
conda activate nextflow
mkdir -p ~/db && cd ~/db
amrfinder_update -d ~/db/amrfinder                                   # needs the amrfinderplus env, or let the pipeline do it
curl -LO https://card.mcmaster.ca/download/0/broadstreet-v4.0.2.tar.bz2 && mkdir -p card && mv broadstreet-v4.0.2.tar.bz2 card/
genomad download-database ~/databases                                # ~1.4 GB -> ~/databases/genomad_db
# skani reference: nothing to do for S. pneumoniae (`skani_reference: auto` uses the bundled type strain NCTC 7465).
# Other species: download the type strain and set skani_reference to its path, e.g. S. aureus:
#   python $PIPELINE_DIR/bin/fetch_reference.py GCF_026167765.1 ~/db/reference/GCF_026167765.1.fna.gz
# PopPUNK database (only with run_poppunk: true; otherwise the pipeline downloads it on first use, see below)
conda create -n ppdb -c conda-forge python aria2 lbzip2 pigz && conda activate ppdb
python $PIPELINE_DIR/bin/provision_poppunk_db.py --list                            # species with a published DB
python $PIPELINE_DIR/bin/provision_poppunk_db.py --species 'Streptococcus pneumoniae' --threads 8 \
    --dest ~/databases/poppunk/Streptococcus_pneumoniae/poppunk_db                 # GPS v11 + GPSC CSV, ~4.8 GB

# each run
mkdir -p ~/amr_run/logs && cd ~/amr_run
cp $PIPELINE_DIR/params.hpc.yaml .            # edit species, outdir, database paths
sbatch $PIPELINE_DIR/run_pipeline.sbatch params.hpc.yaml
```

### UCL Computer Science cluster (SGE)
```bash
git clone https://github.com/vargasrichards/amr-pipeline.git ~/pipelines/amr-pipeline   # run_pipeline.qsub default
conda create -n nextflow -c conda-forge -c bioconda 'nextflow>=25.10.4' openjdk=17
echo 'export NXF_CONDA_CACHEDIR=/SAN/<group>/<you>/nxf/conda' >> ~/.bashrc     # shared env cache off home
# databases as above, under /SAN/<group>/<you>/db; build conda envs or test internet in an interactive session:
qrsh -l tmem=8G,h_vmem=8G,h_rt=2:0:0

# each run
mkdir -p /SAN/<group>/<you>/amr_run/logs && cd /SAN/<group>/<you>/amr_run
cp ~/pipelines/amr-pipeline/params.ucl_cs.yaml .          # edit species, outdir, database paths
# Nextflow runs on the submit host and submits every task itself; compute nodes cannot submit, so do not qsub it
ssh askey
tmux new -s amr                                              # detach: Ctrl-b d; return: tmux attach -t amr
cd /SAN/<group>/<you>/amr_run
BASE=/SAN/<group>/<you> PIPELINE_DIR=~/pipelines/amr-pipeline bash ~/pipelines/amr-pipeline/run.sh params.ucl_cs.yaml
qstat -u $USER                                               # exit status of finished jobs: qacct -j <job id>
```
- **Resources:** every task is submitted with `-pe smp <cpus>`, `-l h_rt=<time>` and memory **per slot**
  (`tmem`, `h_vmem`, `h_rss`, `mem_free` = task memory / cpus), plus `-S /bin/bash` and `-R y` for multi-core tasks.
  Retries scale memory and time as on SLURM (`conf/base.config`).
- **Virtual memory:** `h_vmem` is a hard limit on virtual memory. If a task dies at the limit (mmseqs2 in geNomad,
  DIAMOND in CheckM2), set `sge_vmem_factor: 1.5`.
- **Options:** `sge_queue` (`-q`), `sge_options` (e.g. `-P <project>`), `sge_scratch: /scratch0/<you>` with
  `sge_tscratch: 20G` to run tasks on node-local disk. Generic SGE clusters: `-profile sge` requests `h_rss,mem_free`
  per slot; change the resources with `sge_mem_resources`.
- **conda:** install it under `/SAN`; the profile puts the launching shell's conda on each task's `PATH`.
- **Internet:** `run.sh` sends discovery and downloads to SGE (`--internet_executor sge`). Check that CS compute nodes
  reach NCBI (`curl -I https://api.ncbi.nlm.nih.gov` inside `qrsh`); if they do not, run the head job's network steps
  elsewhere and pass `resolution:` or `seed_genome_dirs:`.
- **funcscan:** with `ucl_cs`, the nested nf-core/funcscan run uses `conf/funcscan_ucl_cs.config` (SGE, same resources).

### Both clusters
- **ESKAPE presets:** `conf/eskape/{efm,sau,kpn,aba,pae,ent}.yaml`, one per species, with type-strain skani references
  (download with `bin/fetch_reference.py`), PopPUNK settings and a 200-genome pilot default; see `conf/eskape/README.md`.
- **Profiles:** `slurm`/`lshtm`, `sge` or `ucl_cs` combined with one of `conda`, `mamba`, `singularity` or `apptainer`; `local`; `test` (6 genomes,
  species mode).
- **Head job:** runs discovery and the rate-limited downloads (`internet_executor = local`). Keep `ncbi_rps` ≤ 4
  (≤ 9 with `NCBI_API_KEY`).
- **Pilot first:** run with `max_genomes: 200`, then tune resources from `pipeline_info/trace.tsv` (`peak_rss`,
  `realtime`) in `conf/base.config`.
- **Relaunch:** re-running the same `sbatch` / `qsub` command resumes the run.
- **PopPUNK databases** (`run_poppunk: true`): species listed in `poppunk_db_sheet` use your own database paths.
  For any other species with a published database on the [PopPUNK databases page](https://www.bacpop.org/poppunk-databases/),
  `POPPUNK_DB` provisions it into `poppunk_db_store/<Species_key>/poppunk_db/` and later runs reuse it (Nextflow
  `storeDir`; the task is skipped once the folder is complete). The catalogue is
  `assets/poppunk_db_catalogue.tsv`: one row per species, version and flavour, with URL, size, the
  external-cluster CSV and link status. Refresh it with `bin/poppunk_db_catalogue.py --check --out assets/poppunk_db_catalogue.tsv`.
  - **Choice:** the reference-only database (`poppunk_db_flavour: refs`) is enough for assignment and much smaller.
    S. pneumoniae is published only as the full GPS database (v11, 45,035 isolates, 4.8 GB), which is used together
    with the GPSC external clusters CSV.
  - **Transfer:** `aria2c` with 8 resumable connections (falls back to a resumable Python download) and a size check
    against the server. Unpacking uses `lbzip2`/`pigz` in parallel. Archive layouts differ between species, so the
    database folder is located and renamed to the name PopPUNK expects. The archive is deleted afterwards and
    `poppunk_db.json` records the provenance. `poppunk_db_protocol: ftp` switches EBI links to FTP.
  - **No internet in the head job:** run `provision_poppunk_db.py` on the login node (above) with
    `--dest <poppunk_db_store>/<Species_key>/poppunk_db`, and the pipeline will reuse it.

## PAN-GWES (optional)
[PAN-GWES](https://github.com/jurikuronen/PANGWES) (Kuronen et al. 2024, *Genome Research* 34:1081) looks for pairs of
loci that are inherited together more often than chance across a species, without phenotypes or a reference genome.
It builds a de Bruijn graph of all genomes and scores every pair of unitigs (graph nodes) by mutual information.
It then measures how far apart the two unitigs of a pair are in each genome's own graph. Pairs far apart with high
mutual information point to co-selection or epistasis, for example an AMR gene and its compensatory locus. Close pairs
are mostly linkage.

| Step (process) | Tool | Output in `pangwes/<species_key>/` (`STEM` = `<species_key>_k<pangwes_k>`) |
|---|---|---|
| `PANGWES_BUILD` | `gfa_parser`, `unitig_distance` v`pangwes_version` built from the release tag | stored in `pangwes_store/v<version>/` |
| `CUTTLEFISH` | Cuttlefish 2.2.0, GFA 1.0, k = `pangwes_k` (61) | `STEM.gfa1` only with `pangwes_keep_gfa` |
| `GFA_PARSER` | `gfa_parser` | `STEM.samples.tsv` (pseudo-alignment row -> sample) |
| `PANGWES_WEIGHTS` | 1 / PopPUNK lineage size (`pangwes_weights`) | `STEM.sample_weights.tsv` |
| `SPYDRPICK` | SpydrPick 1.2.0, `--maf-threshold pangwes_maf`, `--mi-values pangwes_mi_values` | `STEM.*.spydrpick_couplings.1-based.*edges` |
| `UNITIG_DISTANCE` | `unitig_distance` (mean and, with `pangwes_median`, median distances) | `STEM.ud_0_based` |
| `PANGWES_PLOT` | upstream `gwes_plot.r` | `STEM_gwes_mean_distance.png`, `STEM_gwes_median_distance.png` |
| `PANGWES_PAIRS` | `bin/pangwes_pairs.py` | `STEM.gwes_pairs.tsv`: top `pangwes_max_pairs` pairs by MI with unitig sequences |

- **Sample weights:** upstream recommends supplying `--sample-weights`, because the pseudo-alignment encodes unitig
  presence/absence rather than nucleotides. With `run_poppunk: true` the default (`pangwes_weights: auto`) weights each
  genome by 1 / (genomes in its PopPUNK lineage). Without PopPUNK, SpydrPick's own sequence-identity reweighting is
  used. `none` turns reweighting off. Species without any lineage assignment also fall back to SpydrPick's reweighting.
- **Filters** (plot and `gwes_pairs.tsv`, as in the paper): the pair must be connected in at least
  `pangwes_min_sgg_frac` (5%) of the genome graphs, with a relative SD of the distance of at most 1. `beyond_ld` flags
  pairs at least `pangwes_ld_distance` bp apart.
- **Build:** bioconda's `pangwes` package is still 0.x, so `PANGWES_BUILD` compiles v1.0.0 from source (C++11, no
  dependencies; seconds). It replaces upstream's `-march=native` with portable flags, because a binary built on a login
  node can crash on older compute nodes. It links statically where the toolchain allows. It checks both programs on the
  upstream test data, then stores them in `pangwes_store` for later runs. Like the other downloads it runs in the head
  job (`internet_executor`). If the head job has no internet, build once on the login node:
  ```bash
  git clone --depth 1 --branch v1.0.0 https://github.com/jurikuronen/PANGWES.git && cd PANGWES
  sed -i 's/-march=native/-march=x86-64-v2 -mtune=generic/' mk/flags.mk && make LDFLAGS='-pthread -static'
  D=<pangwes_store>/v1.0.0/pangwes && mkdir -p $D/bin && cp bin/gfa_parser bin/unitig_distance $D/bin/ && cp -r plot_scripts $D/
  ```
- **Resources:** Cuttlefish, SpydrPick and unitig_distance each get 16 CPUs; memory scales with the number of genomes
  (Cuttlefish 16 GB + 1 GB per 25 genomes; SpydrPick 16 GB + 1 GB per 50). Median distances use 60% of the
  `UNITIG_DISTANCE` task memory (`pangwes_median: false` for a faster mean-only run). One failing species does not stop
  the run. Upstream benchmarks: 3,069 *S. pneumoniae* genomes parse in ~10 min with ~1.4 GB.

## Key parameters (full list with defaults in `nextflow.config`)
| group | params |
|---|---|
| target | `species` / `taxon` / `accessions` / `resolution`, `outdir`, `genome_store` |
| selection | `sources` (ncbi,bvbrc), `min_tier`, `include_unassessed`, `allow_atypical`, `max_genomes`, `sample_seed`, tier thresholds (`high_*`, `min_completeness`, `max_contamination`, `max_contigs`, `min_n50`) |
| phylogeny + phyloAMR | `run_phylo` (needs `run_poppunk`), `run_dating`, `bactdating_version`, `dating_iterations`, `dating_model`, `dating_min_dates`, `dating_seed`, `phylo_max_genomes`, `phylo_min_genomes`, `phylo_by_project`, `clonalframe_version/_iterations/_burnin/_seed/_args`, `phyloamr_version`, `corhmm_version`, `phyloamr_model`, `phyloamr_node_states`, `phyloamr_min_tips/_min_state`, `phylo_trait_source`, `phylo_intermediate`, `phylo_drugs`, `run_ne`, `mlesky_version`, `ne_res`, `ne_tau`, `ne_boot`, `ne_min_tips` |
| report figures | `report_area_group` (lineage / mlst / serotype), `report_area_location`, `report_area_palette` (PNWColors), `report_area_top`; lineage_dynamics: `report_time_drugs`, `report_time_min_n`, `report_time_max_drugs`, `report_muller_drug`, `report_muller_location`, `report_muller_bin_years`, `report_tree_cluster`, `report_tree_top`, `report_tree_min_tips`; tree annotation and origins: `report_tree_drugs`, `report_tree_max_drugs`, `report_tree_classes`, `report_tree_origin`, `report_tree_origin_drug`, `report_origin_top_classes` |
| sampling bias | `project_max_genomes` (cap per sample project), `project_balance` (equal share of `max_genomes` per project), `oldest_frac` (share of the quota reserved for the earliest isolates), `resolve_run_studies` (ENA lookup of the study behind Pathogen Detection re-assemblies), `assembly_only_projects`; see docs/CONTRACT.md "Sample projects" |
| QC | `checkm2_mode`, `checkm2_db`, `allow_missing_checkm`, `skani_reference`, `skani_min_ani`, `skani_min_af`, `length_tolerance`, `gc_tolerance`, `max_n_fraction`, `qc_batch_size` |
| AMRFinderPlus | `run_amrfinder`, `amrfinder_db`, `amrfinder_plus` |
| RGI | `run_rgi`, `card_db`, `card_version`, `rgi_low_quality`, `rgi_include_loose`, `rgi_include_nudge`, `rgi_min_identity`, `rgi_min_coverage`, `rgi_variant_genus` |
| geNomad | `run_genomad`, `genomad_db`, `genomad_splits`, `genomad_mode` |
| MGE clusters | `run_mge_clusters`, `mge_cluster_mode` (align / kmer), `mge_vclust_max_seqs`, `mge_vclust_kmers_fraction`, `mge_vclust_batch_size`, `mge_cluster_min_length`, `mge_length_bins`, `mge_plasmid_min_kmers`, `mge_plasmid_min_ident`, `mge_plasmid_ani`, `mge_plasmid_qcov`, `mge_plasmid_gani`, `mge_plasmid_resolution`, `mge_virus_ani`, `mge_virus_qcov` |
| report | `run_report`, `report_min_n`, `report_bin_years` |
| PopPUNK | `run_poppunk`, `poppunk_db_sheet`, `poppunk_auto_db`, `poppunk_db_store`, `poppunk_db_flavour`, `poppunk_db_version`, `poppunk_db_protocol`, `poppunk_db_catalogue`, `poppunk_denovo`, `poppunk_denovo_min` |
| PAN-GWES | `run_pangwes`, `pangwes_version`, `pangwes_store`, `pangwes_min_genomes`, `pangwes_k`, `pangwes_keep_gfa`, `pangwes_weights`, `pangwes_maf`, `pangwes_mi_values`, `pangwes_spydrpick_args`, `pangwes_median`, `pangwes_min_sgg_frac`, `pangwes_rsd_max`, `pangwes_ld_distance`, `pangwes_max_pairs` |

## Outputs (`outdir/`; schemas in docs/CONTRACT.md)
- `discover/`: `candidates.tsv` (every assembly with its tier and the reason), `discover_summary.txt`.
- `fetch/`, `metadata/`: `metadata.tsv` and `phenotypes_collapsed.tsv` (BV-BRC laboratory AST).
- `qc/`: `qc_summary.tsv` (per-genome metrics and `fail_reasons`), `qc_report.txt`.
- `amrfinder/`, `rgi/`: standardised long hits, gene and class presence matrices, per-genome summaries, per-genome raw
  output.
- `genomad/`: `genomad_elements.tsv`, `genomad_genome_summary.tsv`, per-genome summaries.
- `mge_amr/amr_locations.tsv`: each AMR gene located on the chromosome, a plasmid, a provirus or a virus.
- `mge_clusters/` (`run_mge_clusters`, on by default): geNomad elements clustered with
  [vclust](https://github.com/refresh-bio/vclust) into plasmid taxonomic units (`PTU_*`, IMG/PR settings) and
  virus/provirus vOTUs (`vOTU_*`, MIUViG 95% ANI / 85% coverage). Identical sequences are clustered once
  (`vclust deduplicate`) and the k-mer prefilter is capped (`mge_vclust_max_seqs` 200, `mge_vclust_kmers_fraction`
  0.2) so large, redundant collections (thousands of near-identical prophages) stay tractable;
  `mge_cluster_mode: kmer` skips the alignment for a fast, approximate clustering on k-mer identities. `mge_clusters.tsv` (per element),
  `mge_cluster_summary.tsv` (per cluster: genome prevalence, lengths, AMR genes, conjugative plasmids) and
  `mge_length_bins.tsv` (per element class × length bin: elements, genomes, clusters, % carrying AMR genes).
  Report figures `mge_length_bins` and `mge_clusters` (the latter with a cluster × PopPUNK lineage heatmap when
  lineages exist).
- `compare/`: RGI vs AMRFinderPlus gene- and class-level concordance (Cohen's kappa) and the discordant calls.
- `report/`: `figures/*.png|pdf`, `tables/*.tsv`, `report_index.md`. Includes isolates per stage and S/R calls
  (`isolates_resistance`), MGEs across all genomes (`mge_genomes`) and, when run, PopPUNK lineages (`lineages`),
  composition and resistance through time at one location (`composition_area`, `lineage_dynamics`, `lineage_trees` - the latter
  with the lineage's dated tree (BactDating, credible interval per node) and a ggmuller Muller plot of the phyloAMR resistance clades when `run_phylo` is on) and Gubbins
  recombination (`recombination`); the full list is in `assets/amrplots/README.md`.
  `resistance_origins` classifies every determinant by the **type of genetic change** behind it - a point
  mutation, or an acquired gene, split by whether geNomad put it on a plasmid or a prophage - from the
  `mechanism` column of the hit tables joined to `mge_amr/amr_locations.tsv`; no extra tool is run. The tree
  panels carry that through to each tip, alongside a susceptible/resistant square per antibiotic and a bar for
  the number of drug classes the genome has a determinant for (`docs/CONTRACT.md`, v1.5). Note that
  "acquired gene (no MGE)" means geNomad detected no element on that contig, not that the gene is native.
- `pangwes/<species_key>/` (`run_pangwes`): SpydrPick couplings, unitig_distance results, GWES Manhattan plots,
  `*.gwes_pairs.tsv`, `*.samples.tsv` and, with PopPUNK weights, `*.sample_weights.tsv`.
- `pipeline_info/`: trace, timeline, report and DAG.

## Extending
- **Plots:** `assets/amrplots/` is a documented R module (readers, statistics, marker states, QC, AMR, concordance, MGE,
  maps, phenotype, lineage and recombination figures). `bin/make_report.R` is its command-line driver and can be run on
  any finished `outdir`. A new figure is a function returning a ggplot (or NULL to skip) registered in `run_report()`
  with `emit_figure()`; new files go in `AMRPLOTS_FILES` (`R/load.R`), new input tables in `R/io.R` and in the REPORT
  inputs in `main.nf`. See `assets/amrplots/README.md`.
- **Genotype states (genotype vs lab):** taken only from pinned published sources - AMRrules (ESGEM-AMR) for
  AMRFinderPlus, CARD drug classes for RGI and the CDC PBP predictor for pneumococcal beta-lactams; no hand-written
  rules. Provenance, matching and caveats: `docs/MARKERS.md`. Newer AMRrules rulesets: raise `amrrules_version`.
- **New tool:** add a module that writes `<tool>_hits.tsv` in the CONTRACT schema. Presence matrices, comparisons and
  plots then work unchanged.
- **Interface docs:** each component documents its interface and tests in `docs/tracks/*.md`.

## Testing and CI

GitHub Actions (`.github/workflows/ci.yml`) runs on every push to `main` and every pull request. Each job is offline
(no NCBI/BV-BRC access, no tools or databases), so the whole workflow takes a few minutes:

| Job | Checks | Run locally |
|---|---|---|
| lint | `nextflow lint` of the pipeline, modules, configs and track test workflows | `nextflow lint main.nf modules/ nextflow.config conf/` |
| python | stdlib unit tests (Python 3.11 and 3.12); contract check of the committed example outputs | `python -m unittest discover -s tests/retrieval -p 'test_*.py'`; `python tests/annotation/check_contract.py tests/data` |
| stub | full pipeline under `-stub` (default and all optional branches) with a contract check of its outputs; the three track test workflows; the diagram above must match the code | `nextflow run main.nf -stub -profile local --species 'Streptococcus pneumoniae' --max_genomes 5`; `bash docs/make_dag.sh --check` |
| sge | full pipeline under `-stub` with `-profile ucl_cs` and `sge` against a mock `qsub`/`qstat` (`tests/sge/bin/`); checks every job's `-pe`, `h_rt` and per-slot memory requests | see `tests/sge/mock.config` |
| plotting | R report on the committed fixtures, then the regression tests (R environment: `.github/ci/r-env.yml`) | `bash tests/plotting/run_tests.sh` |

- After changing the wiring in `main.nf` or a subworkflow, regenerate the diagram with `bash docs/make_dag.sh`, then
  commit `docs/dag.mmd` and `README.md`.
- The S. pneumoniae plotting regression fixture (`tests/plotting/fixtures/spn/`, 30 MB) is not in git. CI skips
  those checks; locally, `run_tests.sh` rebuilds the fixture from the CARD analysis folders when they exist.
- Releases (`.github/workflows/release.yml`): pushing a tag `vX.Y.Z` that equals `manifest.version` in
  `nextflow.config` re-runs CI, then publishes a GitHub release with a source archive and its SHA-256.
- `tests/integration/local.config`: a real end-to-end run on a laptop, using pre-built conda environments (see the
  header of that file).

### Phylogeny and phyloAMR (optional)
```bash
# per PopPUNK lineage cluster: subsample -> SKA2 alignment -> ClonalFrame2 -> phyloAMR
nextflow run main.nf -profile ucl_cs,conda -params-file params.ucl_cs.yaml \
    --run_poppunk true --run_phylo true --phylo_max_genomes 50
```
- **ClonalFrame2** ([Didelot & Falush 2026]);
  [repository](https://github.com/xavierdidelot/ClonalFrame2)) estimates the clonal genealogy while accounting for
  recombination. It is a Bayesian MCMC over trees, so each cluster is subsampled to `phylo_max_genomes`
  (default 50); `phylo_by_project: true` spreads those slots over sample projects. The medoid tree and the
  posterior estimates of rho, delta, nu and r/m are written per cluster.
- **phyloAMR** ([Gontjes et al. 2025](https://doi.org/10.1093/infdis/jiaf478);
  [repository](https://github.com/kylegontjes/phyloAMR)) reconstructs ancestral resistance states on that tree
  with corHMM and reports, per antibiotic, how often resistance was gained and lost and which isolates belong to
  episodes of emergence (singletons) or spread (phylogenetic clusters). The states are the report's own
  (laboratory phenotype where known, else the genotype prediction).
- **Software:** ClonalFrame2 is built from source and corHMM + phyloAMR are installed into an R library, both once
  per version into a `storeDir`, so later runs reuse them. Both steps need internet in the head job.
- **Cost:** the MCMC dominates. Start with one species, `phylo_max_genomes: 25` and the default
  `clonalframe_iterations`, then check the traces in `phylo/<cluster>/<cluster>.cf2.log` before scaling up.

## Caveats
- Container tags in `conf/base.config` follow current bioconda builds but were not pulled here. The conda specs are the
  tested-by-name fallback. REPORT has no public container; use Wave (`wave.strategy = 'conda'`) or a custom image with
  singularity.
- CheckM2 integration is unit-tested and stub-tested, but CheckM2 itself was not run in development (its database is
  ~3 GB).
- BV-BRC-only assemblies (no NCBI accession) are listed in `discover/bvbrc_genomes.tsv` but not downloaded.
- geNomad "plasmid" calls in draft genomes include plasmid-like integrative elements (e.g. pneumococcal Tn916-family
  contigs). Interpret them as plasmid-like MGEs.
- PAN-GWES: the stub run and the helper scripts are tested in CI, and the `gfa_parser`/`unitig_distance` build and the
  helper scripts were checked on the upstream test data. Cuttlefish and SpydrPick were not run in development. The
  GWES plots are upstream's `gwes_plot.r` unchanged; they are not part of `report/`.
- Restricting RGI variant models to the target genus also drops valid mutation calls whose best CARD model comes from
  another genus (e.g. *K. pneumoniae* gyrA/parC). AMRFinderPlus `--organism` covers these.
