# ESKAPE presets

One params file per ESKAPE species, in the layout of `params.hpc.yaml` (LSHTM HPC paths; edit `outdir`,
`genome_store` and the database paths for another system). Each runs in its own launch directory.

| File | Species | skani reference (type material) | AMRFinderPlus organism | PopPUNK | NCBI assemblies* |
|---|---|---|---|---|---|
| `efm.yaml` | *Enterococcus faecium* | GCF_029023785.1 (DSM 20477) | Enterococcus_faecium | published v2 | 49,857 |
| `sau.yaml` | *Staphylococcus aureus* | GCF_026167765.1 (DSM 20231) | Staphylococcus_aureus | published v1 | 171,574 |
| `kpn.yaml` | *Klebsiella pneumoniae* | GCF_006364295.1 (ATCC 13883 / FDAARGOS_775) | Klebsiella_pneumoniae | published v3 | 182,346 |
| `aba.yaml` | *Acinetobacter baumannii* | GCF_009035845.1 (ATCC 19606) | Acinetobacter_baumannii | published v1 | 77,139 |
| `pae.yaml` | *Pseudomonas aeruginosa* | GCF_001045685.1 (DSM 50071) | Pseudomonas_aeruginosa | published v1 | 77,926 |
| `ent.yaml` | *Enterobacter hormaechei* | GCF_019048245.1 (FDAARGOS 1433) | Enterobacter_cloacae (set by `amrfinder_organism`) | de novo | 21,931 |

\* NCBI Datasets `genome/taxon` total on 8 Dec 2026, GCA and GCF counted separately (roughly half are unique
isolates after GCA/GCF pairing and BioSample de-duplication).

References were chosen from NCBI's type-material assemblies (`filters.type_material=true`), complete genomes
preferred. AMRFinderPlus organisms are from its database `taxgroup.tsv` (2026-10-29.1); the pipeline maps species
and genus names automatically, and `amrfinder_organism` overrides the mapping (needed for *E. hormaechei*, which
AMRFinderPlus covers as `Enterobacter_cloacae`). PopPUNK databases are from `assets/poppunk_db_catalogue.tsv`.

## Running

```bash
PIPELINE_DIR=~/amr-pipeline/amr-pipeline
for k in efm sau kpn aba pae ent; do
  mkdir -p ~/amr_run/$k && cp $PIPELINE_DIR/conf/eskape/$k.yaml ~/amr_run/$k/params.yaml
done
# skani references, once (login node has internet)
for a in GCF_029023785.1 GCF_026167765.1 GCF_006364295.1 GCF_009035845.1 GCF_001045685.1 GCF_019048245.1; do
  python3 $PIPELINE_DIR/bin/fetch_reference.py $a ~/db/reference/$a.fna.gz
done
cd ~/amr_run/efm && PIPELINE_DIR=$PIPELINE_DIR sbatch $PIPELINE_DIR/run_pipeline.sbatch params.yaml
```

* **Pilot first.** Every preset has `max_genomes: 200`. Check `pipeline_info/trace.tsv` and the report, then set
  `max_genomes: 0` and relaunch with `-resume` from the same directory.
* **NCBI rate.** `ncbi_rps` is a budget shared by every run downloading at the same time (≤5 req/s, ≤10 with
  `NCBI_API_KEY`). Lower it (e.g. 2 + 2) when two species download concurrently, or stagger the runs.
* **Shared store.** All presets share `genome_store` and the pinned databases; assemblies are downloaded once.
* **Gubbins** is off (`run_gubbins: false`); with it on, REPORT waits until every lineage's Gubbins job ends.
* **Species boundaries.** skani at 95% ANI and 50% aligned fraction against the type strain removes genomes that
  NCBI files under the species but belong to a sister species (e.g. *E. lactis* in *E. faecium*, *K. variicola*
  in *K. pneumoniae*, *P. paraeruginosa* in *P. aeruginosa*). Run sister species with their own preset.
