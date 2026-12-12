#!/usr/bin/env python3
"""
collate_tsv.py - concatenate TSV files that need not share the same columns.

Used by the phylo track, whose per-cluster tables come from phyloAMR and can carry different columns depending
on the reconstruction (a marginal reconstruction adds confidence columns, a skipped cluster writes a short
status row). The output header is the union of the input headers in first-seen order, missing values are empty,
and row order follows the input order. Empty or header-only files contribute their columns and no rows.

Usage: collate_tsv.py --out merged.tsv part1.tsv part2.tsv ...
"""
import argparse, csv, sys


def collate(paths):
    """Paths -> (columns, rows): union of the headers, rows in input order."""
    cols, rows = [], []
    for p in paths:
        with open(p, newline="") as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            if rd.fieldnames is None:
                continue
            for c in rd.fieldnames:
                if c not in cols:
                    cols.append(c)
            rows += list(rd)
    return cols, rows


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", required=True)
    p.add_argument("parts", nargs="*")
    a = p.parse_args(argv)
    cols, rows = collate([x for x in a.parts if x])
    cols = cols or ["cluster"]
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore", lineterminator="\n", restval="")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r[k]) for k in cols})
    print("[collate] %s: %d rows, %d columns from %d files" % (a.out, len(rows), len(cols), len(a.parts)),
          file=sys.stderr)


if __name__ == "__main__":
    main()
