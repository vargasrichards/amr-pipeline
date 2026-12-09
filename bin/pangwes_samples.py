#!/usr/bin/env python3
"""
pangwes_samples.py - PAN-GWES sample bookkeeping (stdlib only).

  order    map gfa_parser's pseudo-alignment records back to samples.
           gfa_parser names each FASTA record <reference index>_<name>, where the 1-based reference index is the
           position of the assembly in the list given to Cuttlefish. Reads only the '>' headers (the sequences can
           be gigabytes), so pass the output of `grep '^>' STEM.fasta`.
             --list assemblies.txt --headers headers.txt --out STEM.samples.tsv
           STEM.samples.tsv: sgg_index (0-based row in the pseudo-alignment), reference_index, sample, record

  weights  SpydrPick --sample-weights from PopPUNK lineages: weight = 1 / (number of genomes of the species in the
           sample's lineage), the usual population-structure correction for bacterial GWES. Samples without a
           lineage count as singletons (weight 1).
             --samples STEM.samples.tsv --lineages sample_lineages.tsv --species 'Genus species' --out-prefix STEM
           STEM.weights             one weight per line, in pseudo-alignment order (SpydrPick format)
           STEM.sample_weights.tsv  sample, lineage, lineage_size, weight
           Writes an empty STEM.weights when no sample of the species has a lineage (SpydrPick then uses its own
           sequence-identity reweighting).
"""
import argparse
import csv
import os
import re
import sys
from collections import Counter

HEADER = re.compile(r"^>(\d+)_(.*)$")


def sample_from_path(p):
    """genomes/GCF_000001.1.fna.gz -> GCF_000001.1"""
    b = os.path.basename(p.strip())
    for ext in (".gz", ".fna", ".fasta", ".fa"):
        if b.endswith(ext):
            b = b[: -len(ext)]
    return b


def order(list_file, headers_file, out):
    with open(list_file) as fh:
        samples = [sample_from_path(l) for l in fh if l.strip()]
    rows = []
    with open(headers_file) as fh:
        for i, line in enumerate(l for l in fh if l.strip()):
            m = HEADER.match(line.strip())
            if not m:
                sys.exit(f"unexpected pseudo-alignment header: {line.strip()!r}")
            ref = int(m.group(1))
            if not 1 <= ref <= len(samples):
                sys.exit(f"reference index {ref} outside the assembly list (n={len(samples)})")
            rows.append((i, ref, samples[ref - 1], m.group(2)))
    seen = Counter(r[2] for r in rows)
    dup = [s for s, n in seen.items() if n > 1]
    if dup:
        sys.exit(f"samples with more than one pseudo-alignment record: {', '.join(sorted(dup)[:5])}")
    if len(rows) != len(samples):
        sys.exit(f"{len(rows)} pseudo-alignment records for {len(samples)} assemblies")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sgg_index", "reference_index", "sample", "record"])
        w.writerows(rows)
    return rows


def weights(samples_file, lineages_file, species, prefix):
    with open(samples_file, newline="") as fh:
        order_rows = list(csv.DictReader(fh, delimiter="\t"))
    lin = {}
    if lineages_file and os.path.getsize(lineages_file) > 0:
        with open(lineages_file, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if species and r.get("species", "") != species:
                    continue
                label = r.get("cluster") or (f"PP{r['poppunk_cluster']}" if r.get("poppunk_cluster") else "")
                if label:
                    lin[r["sample"]] = label
    names = [r["sample"] for r in order_rows]
    labels = [lin.get(s, "") for s in names]
    size = Counter(l for l in labels if l)
    with open(f"{prefix}.sample_weights.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "lineage", "lineage_size", "weight"])
        ws = []
        for s, l in zip(names, labels):
            n = size[l] if l else 1
            ws.append(1.0 / n)
            w.writerow([s, l, n, f"{1.0 / n:.6g}"])
    with open(f"{prefix}.weights", "w") as fh:
        if size:     # at least one sample has a lineage
            fh.write("\n".join(f"{x:.6g}" for x in ws) + "\n")
    return ws if size else []


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    o = sub.add_parser("order")
    o.add_argument("--list", required=True)
    o.add_argument("--headers", required=True)
    o.add_argument("--out", required=True)
    w = sub.add_parser("weights")
    w.add_argument("--samples", required=True)
    w.add_argument("--lineages", default="")
    w.add_argument("--species", default="")
    w.add_argument("--out-prefix", required=True)
    a = ap.parse_args()
    if a.cmd == "order":
        rows = order(a.list, a.headers, a.out)
        print(f"{len(rows)} samples")
    else:
        ws = weights(a.samples, a.lineages, a.species, a.out_prefix)
        print(f"{len(ws)} lineage weights" if ws else "no lineages for this species: SpydrPick reweighting")


if __name__ == "__main__":
    main()
