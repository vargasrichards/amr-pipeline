# Per-species marker sets

A marker set defines, per antibiotic and per tool, the mutually exclusive **genotype states** used by the
phenotype comparison figures (`trend_by_country`, `resistant_states`) and by
`report/tables/resistant_marker_summary.tsv`. The report uses `<species_key>.tsv` from this directory
(`species_key` = species name with every non-alphanumeric run replaced by `_`, e.g.
`Streptococcus_pneumoniae.tsv`). When no file exists for the species, default states are derived from the
harmonised `drug_class` column of the hit tables (see `assets/amrplots/README.md`).

## Columns

| column | meaning |
|---|---|
| `drug` | Antibiotic, lower case, as in `metadata/phenotypes_collapsed.tsv` (`penicillin`, `trimethoprim/sulfamethoxazole`). Display labels come from `assets/amrplots/antibiotics.tsv`. |
| `tool` | `RGI`, `AMRFinderPlus` or `any` (row applies to both tools). |
| `state` | State label shown in the legend. `No marker` is implicit and must not be listed. |
| `gene_regex` | Rule matched against the tool's own gene names (`gene` column, passing hits only). See grammar below. Case-sensitive Perl regex. |
| `priority` | Evaluation order within drug × tool; the first rule a genome satisfies is its state. |
| `colour` | Fill colour of the state (hex or R colour name). |
| `marker` | Optional, default `true`. `false` = the state is shown but does not count as a resistance marker (e.g. a beta-lactamase for pneumococcal penicillin). |

## gene_regex grammar
- `^erm` — at least one gene matches the regex.
- `^erm & ^(mef|mel)` — every ` & `-separated term is matched by some gene.
- `2/3: ^pbp1a & ^pbp2b & ^pbp2x` — at least 2 of the 3 terms are matched (the `k/N:` prefix).

## Streptococcus_pneumoniae.tsv
Ported from the verified `CARD/amrplots/R/markers.R`: altered-PBP count states (AMRFinderPlus only; CARD
has no pneumococcal PBP models), erm/mef, lnu, tet(M)/other tet, cat, and dfr/sul/fol.
