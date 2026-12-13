# bacterial-amr-genomes (Nextflow DSL2, Nextflow >= 25.10.4)

[![CI](https://github.com/vargasrichards/amr-pipeline/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/vargasrichards/amr-pipeline/actions/workflows/ci.yml) [![Project Status: WIP – Initial development is in progress, but there has not yet been a stable, usable release suitable for the public.](https://www.repostatus.org/badges/latest/wip.svg)](https://www.repostatus.org/#wip)

For one bacterial species, this pipeline:
1. finds every public assembly in **NCBI Datasets** and **BV-BRC** and assigns quality tiers from the metrics each source reports;
2. downloads the high and medium-high quality assemblies;
3. runs **fast QC**;
4. annotates each passing genome with **AMRFinderPlus** (`--organism`, point mutations), **RGI** (CARD, filters adapted to
   assemblies) and **geNomad** (plasmids, proviruses, viruses);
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
    p7(["COLLATE_NODE_DATES"])
    p8(["COLLATE_PHYLO_CLUSTERS"])
    p9(["COLLATE_SUPPORT"])
    p10(["COLLATE_TRANSITIONS"])
    p11(["CUTTLEFISH"])
    p12(["DISCOVER"])
    p13(["FETCH_DOWNLOAD"])
    p14(["FETCH_MERGE"])
    p15(["FETCH_METADATA"])
    p16(["FETCH_PREPARE"])
    p17(["FETCH_RESOLVE"])
    p18(["FUNCSCAN"])
    p19(["GFA_PARSER"])
    p20(["GUBBINS"])
    p21(["MAKE_CLUSTERS"])
    p22(["PANGWES_BUILD"])
    p23(["PANGWES_PAIRS"])
    p24(["PANGWES_PLOT"])
    p25(["PANGWES_WEIGHTS"])
    p26(["PHYLOAMR"])
    p27(["PHYLOAMR_LIB"])
    p28(["PHYLOAMR_TRAITS"])
    p29(["PHYLO_ALIGN"])
    p30(["PHYLO_SUBSAMPLE"])
    p31(["POPPUNK_ASSIGN"])
    p32(["POPPUNK_DB"])
    p33(["POPPUNK_DENOVO"])
    p34(["REPORT"])
    p35(["SKA_ALIGN"])
    p36(["SPYDRPICK"])
    p37(["UNITIG_DISTANCE"])
    subgraph ANNOTATION
    p38(["AMRFINDER_ORGANISM"])
    p39(["AMRFINDER_UPDATE"])
    p40(["AMRRULES"])
    p41(["AMRRULES_DB"])
    p42(["AMR_LOCATIONS"])
    p43(["CARD_DOWNLOAD"])
    p44(["COLLATE_AMRFINDER"])
    p45(["COLLATE_GENOMAD"])
    p46(["COLLATE_RGI"])
    p47(["COLLATE_SPN_PBP"])
    p48(["COMPARE_TOOLS"])
    p49(["GENOMAD"])
    p50(["GENOMAD_DB"])
    p51(["MGE_CLUSTER_SUMMARY"])
    p52(["MGE_SEQUENCES"])
    p53(["RGI_DB"])
    p54(["RGI_MAIN"])
    p55(["SPN_PBP"])
    p56(["SPN_PBP_DB"])
    p57(["VCLUST"])
    end
    subgraph GENOME_QC
    p58(["CHECKM2_DATABASE"])
    p59(["CHECKM2_PREDICT"])
    p60(["QC_CHECKM2_TODO"])
    p61(["QC_SUMMARY"])
    p62(["SEQKIT_STATS"])
    end
    p0 --> p34
    p0 --> p6
    p0 --> p7
    p1 --> p3
    p10 --> p34
    p11 --> p19
    p12 --> p17
    p12 --> p30
    p12 --> p34
    p12 --> p60
    p12 --> p61
    p13 --> p14
    p14 --> p11
    p14 --> p18
    p14 --> p29
    p14 --> p31
    p14 --> p32
    p14 --> p33
    p14 --> p35
    p14 --> p38
    p14 --> p49
    p14 --> p54
    p14 --> p55
    p14 --> p56
    p14 --> p59
    p14 --> p60
    p14 --> p61
    p14 --> p62
    p15 --> p0
    p15 --> p28
    p15 --> p34
    p15 --> p60
    p15 --> p61
    p16 --> p13
    p16 --> p14
    p17 --> p14
    p17 --> p15
    p17 --> p16
    p19 --> p23
    p19 --> p25
    p19 --> p36
    p19 --> p37
    p2 --> p0
    p2 --> p26
    p2 --> p34
    p2 --> p4
    p2 --> p9
    p20 --> p34
    p21 --> p25
    p21 --> p30
    p21 --> p34
    p21 --> p35
    p22 --> p19
    p22 --> p24
    p22 --> p37
    p25 --> p36
    p26 --> p10
    p26 --> p5
    p26 --> p8
    p27 --> p0
    p27 --> p26
    p28 --> p26
    p28 --> p34
    p29 --> p0
    p29 --> p3
    p3 --> p2
    p30 --> p29
    p31 --> p21
    p32 --> p31
    p33 --> p21
    p35 --> p20
    p36 --> p37
    p37 --> p23
    p37 --> p24
    p38 --> p40
    p38 --> p44
    p39 --> p38
    p39 --> p41
    p4 --> p34
    p40 --> p28
    p40 --> p34
    p40 --> p44
    p41 --> p40
    p42 --> p34
    p42 --> p51
    p43 --> p53
    p44 --> p28
    p44 --> p34
    p44 --> p42
    p44 --> p48
    p45 --> p34
    p45 --> p42
    p45 --> p51
    p45 --> p52
    p46 --> p28
    p46 --> p34
    p46 --> p42
    p46 --> p48
    p47 --> p28
    p47 --> p34
    p48 --> p34
    p49 --> p45
    p49 --> p52
    p5 --> p34
    p50 --> p49
    p51 --> p34
    p52 --> p51
    p52 --> p57
    p53 --> p46
    p53 --> p54
    p54 --> p46
    p55 --> p47
    p56 --> p47
    p56 --> p55
    p57 --> p51
    p58 --> p59
    p59 --> p61
    p6 --> p34
    p60 --> p58
    p60 --> p59
    p61 --> p11
    p61 --> p18
    p61 --> p21
    p61 --> p28
    p61 --> p29
    p61 --> p31
    p61 --> p32
    p61 --> p33
    p61 --> p34
    p61 --> p35
    p61 --> p38
    p61 --> p44
    p61 --> p45
    p61 --> p46
    p61 --> p49
    p61 --> p54
    p61 --> p55
    p61 --> p56
    p62 --> p61
    p7 --> p34
    p8 --> p34
    p9 --> p34
```
<!-- dag:end -->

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
- **PAN-GWES** (`run_pangwes: true`) follows the upstream pipeline
  ([examples/README.md](https://github.com/jurikuronen/PANGWES/blob/main/examples/README.md#running-the-pan-gwes-pipeline))
  once per species with at least `pangwes_min_genomes` (50) QC-pass genomes. See the PAN-GWES section below.
- **Batching** keeps a run to about 10^3 scheduler jobs rather than 10^5:
  - QC uses `qc_batch_size` genomes per job (default 250); annotation uses `annot_batch_size` (default 50).
  - Batches are sorted by accession, so `-resume` hits.
  - Downloads go to a persistent `genome_store` and resume per shard.

## Running on the HPC
Two clusters have ready-made profiles and launch scripts; other SLURM or SGE clusters can use `slurm` or `sge`.

| cluster | scheduler | profile | head job | params template |
|---|---|---|---|---|
| LSHTM HPC | SLURM | `lshtm` (= `slurm`) | `sbatch run_pipeline.sbatch` | `params.hpc.yaml` |
| UCL Computer Science HPC | SGE | `ucl_cs` | `qsub run_pipeline.qsub` | `params.ucl_cs.yaml` |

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
# skani reference: species type strain, e.g. S. pneumoniae NCTC 7465 = GCF_001457635.1 (tests/data/reference/)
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
# from tails.cs.ucl.ac.uk, log in to a bioinformatics login node (pchuckle or morecambe); no computation there.
# Work from a project store (/SAN/...): CS home is small and not backed up.
git clone https://github.com/vargasrichards/amr-pipeline.git ~/pipelines/amr-pipeline   # run_pipeline.qsub default
conda create -n nextflow -c conda-forge -c bioconda 'nextflow>=25.10.4' openjdk=17
echo 'export NXF_CONDA_CACHEDIR=/SAN/<group>/<you>/nxf/conda' >> ~/.bashrc     # shared env cache off home
# databases as above, under /SAN/<group>/<you>/db; build conda envs or test internet in an interactive session:
qrsh -l tmem=8G,h_vmem=8G,h_rt=2:0:0

# each run
mkdir -p /SAN/<group>/<you>/amr_run/logs && cd /SAN/<group>/<you>/amr_run
cp ~/pipelines/amr-pipeline/params.ucl_cs.yaml .          # edit species, outdir, database paths
qsub run_pipeline.qsub params.ucl_cs.yaml                   # or: qsub -v PIPELINE_DIR=...,PROFILE=ucl_cs,singularity ...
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
- **Internet:** discovery and downloads run in the head job (`internet_executor: local`). Check that CS compute nodes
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
| phylogeny + phyloAMR | `run_phylo` (needs `run_poppunk`), `run_dating`, `bactdating_version`, `dating_iterations`, `dating_model`, `dating_min_dates`, `dating_seed`, `phylo_max_genomes`, `phylo_min_genomes`, `phylo_by_project`, `clonalframe_version/_iterations/_burnin/_seed/_args`, `phyloamr_version`, `corhmm_version`, `phyloamr_model`, `phyloamr_node_states`, `phyloamr_min_tips/_min_state`, `phylo_trait_source`, `phylo_intermediate`, `phylo_drugs` |
| report figures | `report_area_group` (lineage / mlst / serotype), `report_area_location`, `report_area_palette` (PNWColors), `report_area_top`; lineage_dynamics: `report_time_drugs`, `report_time_min_n`, `report_time_max_drugs`, `report_muller_drug`, `report_muller_location`, `report_muller_bin_years`, `report_tree_cluster`, `report_tree_top`, `report_tree_min_tips` |
| sampling bias | `project_max_genomes` (cap per sample project), `project_balance` (equal share of `max_genomes` per project), `resolve_run_studies` (ENA lookup of the study behind Pathogen Detection re-assemblies), `assembly_only_projects`; see docs/CONTRACT.md "Sample projects" |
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
- **ClonalFrame2** ([Didelot & Falush 2007](https://doi.org/10.1534/genetics.106.063305);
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
