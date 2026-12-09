# PAN-GWES track

Owns: `modules/pangwes.nf`, `bin/pangwes_samples.py`, `bin/pangwes_pairs.py`, `tests/retrieval/test_pangwes.py`,
`docs/tracks/pangwes.md`. Output schemas: `docs/CONTRACT.md` (`pangwes/`).

Upstream: <https://github.com/jurikuronen/PANGWES> (v1.0.0), pipeline steps from
[examples/README.md](https://github.com/jurikuronen/PANGWES/blob/main/examples/README.md#running-the-pan-gwes-pipeline).
Cite Kuronen et al. 2024, *Genome Research* 34(7):1081-1088, doi:10.1101/gr.278485.123, plus Cuttlefish and SpydrPick.

## Wiring (main.nf, `run_pangwes`)
QC-pass genomes are grouped per species (sorted by sample). Species with fewer than `pangwes_min_genomes` genomes are
logged and skipped. Every process carries `meta = [skey, species, n, stem]`, with `stem = <skey>_k<pangwes_k>`.

```
ch_pass --(per species)--> CUTTLEFISH --> GFA_PARSER (+ PANGWES_BUILD.tools) --fasta--> SPYDRPICK --> UNITIG_DISTANCE
                                               |--samples--> PANGWES_WEIGHTS (+ lineages/sample_lineages.tsv)  ^
                                               |--graph (unitigs, paths, paths dir)-------------------------------+
UNITIG_DISTANCE --> PANGWES_PLOT (gwes_plot.r)      UNITIG_DISTANCE + unitigs --> PANGWES_PAIRS
```

## Process interface

| Process | Input | Output (emit) | Software |
|---|---|---|---|
| `PANGWES_BUILD` | `val version` | `pangwes/` with `bin/{gfa_parser,unitig_distance}`, `plot_scripts/`, `pangwes_version.txt` (`tools`); storeDir `pangwes_store/v<version>` | gxx 14 / `gcc:14` |
| `CUTTLEFISH` | `tuple meta, path(genomes, stageAs: 'genomes/*')` | `tuple meta, STEM.gfa1, assemblies.txt` (`gfa`) | cuttlefish 2.2.0 |
| `GFA_PARSER` | `tuple meta, gfa, assemblies, tools` | `fasta`; `graph` = `tuple meta, STEM.unitigs, STEM.paths, STEM_paths/`; `samples` | python 3.11 + static binary |
| `PANGWES_WEIGHTS` | `tuple meta, samples, sample_lineages.tsv` | `weights` (`STEM.weights`, may be empty), `table` | python 3.11 |
| `SPYDRPICK` | `tuple meta, fasta, weights` (`[]` = none) | `couplings`, `outliers` | spydrpick 1.2.0 |
| `UNITIG_DISTANCE` | `tuple meta, unitigs, paths, paths_dir, couplings, tools` | `distances` (`STEM.ud_0_based`) | static binary |
| `PANGWES_PLOT` | `tuple meta, ud, tools` | `plots` (optional) | r-base 4.5 |
| `PANGWES_PAIRS` | `tuple meta, ud, unitigs` | `pairs` (`STEM.gwes_pairs.tsv`) | python 3.11 |

Notes
- Cuttlefish is run without `--ref`/`--read`, i.e. in its Cuttlefish 1 mode, the only one that writes GFA 1.0.
  gfa_parser names pseudo-alignment records `<1-based position in the Cuttlefish list>_<name>`;
  `pangwes_samples.py order` maps them back to samples and fails on any count or index mismatch.
- `STEM.paths` lists `STEM_paths/<i>.edges` relative to the work directory, so `UNITIG_DISTANCE` stages the directory
  under the same name.
- `CUTTLEFISH`, `GFA_PARSER`, `SPYDRPICK`, `UNITIG_DISTANCE` and `PANGWES_PLOT` retry twice, then `ignore`: one
  species failing does not stop the run.

## Tests
- `python -m unittest tests/retrieval/test_pangwes.py`: sample ordering, weights, pair filtering and top-N.
- CI stub run with every optional branch (`--run_pangwes true --pangwes_min_genomes 3`) plus the contract check of
  `*.samples.tsv`, `*.sample_weights.tsv` and `*.gwes_pairs.tsv`.
- Manual check (development): PANGWES v1.0.0 built with the module's flags (`-march=x86-64-v2`, `-static`), then
  gfa_parser -> `pangwes_samples.py order` -> unitig_distance -> `pangwes_pairs.py` on `test_data/test_efc_k31.*`
  (8 genomes, 5,000 queries); static and default builds gave identical distances.
