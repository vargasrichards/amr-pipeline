#!/usr/bin/env python3
"""
make_clusters.py - turn per-species PopPUNK lineages into Gubbins jobs.

cluster id = <species_key>__<label>, label = <external scheme><id> (e.g. GPSC3) when an external
designation exists, else PP<poppunk cluster>. Clusters smaller than --min-size are not run. Clusters
larger than --max-size are subsampled reproducibly (seeded per cluster) and flagged; the reference is
always kept. Reference = best assembly in the cluster (completeness desc, contigs asc, N50 desc).
Outputs: membership.csv (sample,cluster,is_reference), cluster_summary.tsv, sample_lineages.tsv
"""
import argparse, csv, random, re
from collections import defaultdict

def f(x, d):
    try:
        return float(x)
    except (TypeError, ValueError):
        return d

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lineages", nargs="+", required=True)
    ap.add_argument("--qc", required=True)
    ap.add_argument("--min-size", type=int, default=10)
    ap.add_argument("--max-size", type=int, default=500)
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()
    qc = {}
    with open(a.qc, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            qc[r["sample"]] = r
    rows = []
    for p in a.lineages:
        with open(p, newline="") as fh:
            rows += list(csv.DictReader(fh))
    cl = defaultdict(list)
    for r in rows:
        if r["external_cluster"]:
            label = f"{r['external_scheme']}{r['external_cluster']}"
        elif r["poppunk_cluster"]:
            label = f"PP{r['poppunk_cluster']}"
        else:
            label = ""
        r["cluster"] = re.sub(r"[^A-Za-z0-9_.-]+", "_", f"{r['species_key']}__{label}") if label else ""
        if r["cluster"]:
            cl[r["cluster"]].append(r)
    def qkey(s):
        q = qc.get(s, {})
        return (-f(q.get("completeness"), 0), f(q.get("n_contigs"), 1e9), -f(q.get("n50"), 0), s)
    with open("membership.csv", "w", newline="") as mf, open("cluster_summary.tsv", "w", newline="") as sf:
        mw = csv.writer(mf, lineterminator="\n"); mw.writerow(["sample", "cluster", "is_reference"])
        sw = csv.writer(sf, delimiter="\t", lineterminator="\n")
        sw.writerow(["cluster", "species", "n_total", "n_used", "subsampled", "reference", "status"])
        for c in sorted(cl):
            members = sorted(r["sample"] for r in cl[c])
            sp = cl[c][0]["species"]
            if len(members) < a.min_size:
                sw.writerow([c, sp, len(members), 0, "no", "", f"skipped_n<{a.min_size}"]); continue
            ref = sorted(members, key=qkey)[0]
            used, sub = members, "no"
            if len(members) > a.max_size:
                rng = random.Random(f"{a.seed}:{c}")
                used = sorted([ref] + rng.sample([m for m in members if m != ref], a.max_size - 1))
                sub = "yes"
            for m in used:
                mw.writerow([m, c, 1 if m == ref else 0])
            sw.writerow([c, sp, len(members), len(used), sub, ref, "run"])
    with open("sample_lineages.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "species", "poppunk_cluster", "external_scheme", "external_cluster", "mode", "cluster"])
        for r in sorted(rows, key=lambda r: r["sample"]):
            w.writerow([r["sample"], r["species"], r["poppunk_cluster"], r["external_scheme"], r["external_cluster"], r["mode"], r["cluster"]])

if __name__ == "__main__":
    main()
