# Plotting-track tests

```bash
bash tests/plotting/run_tests.sh      # rebuild fixtures, run 3 reports, run 41 checks (~35 s on a laptop)
```

| File | Purpose |
|---|---|
| `make_fixtures.R` | Converts real outputs into CONTRACT-format outdirs `fixtures/spn` and `fixtures/kpn`. |
| `drug_class_map_fixture.tsv`, `gene_aliases_fixture.tsv` | Test-only stand-ins for the Annotation track's `assets/drug_class_map.tsv` / `gene_aliases.tsv`. |
| `test_amrplots.R` | Unit tests (Wilson, kappa, marker rules, defaults, class counting, I/O, skips) and regression checks on rendered reports. |
| `run_tests.sh` | Runs everything; also reports `tests/data/annotation_example/` when it exists. |
| `report_test.nf` + `bin` (symlink to `../../bin`) | Stand-alone Nextflow harness for `modules/report.nf`. |
| `out/` | Scratch output (reports, logs, Nextflow work dir); not needed in version control. |

## Fixture provenance
- **spn** (8,355 *S. pneumoniae* genomes): `CARD/analysis_amrfinder/hits_filtered.tsv` (AMRFinderPlus; passes =
  Type AMR and Scope core, POINT included), raw `CARD/results/*.rgi.txt` (RGI; passes = Perfect/Strict,
  identity ≥ 90, reference length ≥ 80%, variant models only for *Streptococcus*), `CARD/metadata/metadata.tsv`,
  `CARD/genotype_phenotype/phenotypes_collapsed.tsv` (+ `n_records` from `bvbrc_amr_phenotypes.tsv`). The gene
  presence matrices equal the verified `analysis_curated_meta/presence_absence_gene.tsv` (36,536 genome × gene
  pairs) and `analysis_amrfinder/presence_absence_element.tsv` (30,367 pairs) with zero differences.
- **kpn** (1 *K. pneumoniae* complete genome, GCF_009025895.1): geNomad summary in `mobile/genomead_output`,
  replicon names from `mobile/GCF_009025895.1_ASM902589v1_genomic.fna`, `mobile/analysis/GCF_009025895.1.amrfinder.tsv`,
  `mobile/analysis/metadata/`. Its phenotypes are computational only, so `phenotypes_collapsed.tsv` is empty.
  No RGI output exists for it.
- In both, `candidates.tsv` and `qc_summary.tsv` (tiers, qc_status, fail_reasons) are recomputed from the
  reported NCBI/BV-BRC metrics with the CONTRACT thresholds. They exercise the QC figures but are not the
  Retrieval QC track's output (no CheckM2, skani or atypical/MAG flags). compare/ tables are not provided;
  the report computes concordance from the matrices and hit tables.
