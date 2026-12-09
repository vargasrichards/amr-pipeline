#!/usr/bin/env python3
"""
mge_clusters.py - MGE clusters (vclust) and length-bin analysis of geNomad elements (stdlib only).

Inputs
  --elements FILE        genomad/genomad_elements.tsv (every element, clustered or not)
  --genomad-summary FILE genomad/genomad_genome_summary.tsv: genomes with status ok are the denominator
  --ids FILE             mge_ids.tsv from mge_sequences.py (seq_id -> sample, element_id); optional
  --clusters G=FILE ...  vclust cluster output per group (plasmid, virus): object<TAB>cluster (0-based ids);
                         a group without a file is reported unclustered (e.g. its vclust task failed)
  --locations FILE       mge_amr/amr_locations.tsv (optional): AMRFinderPlus genes on each element
  --bins LIST            length breakpoints in bp, e.g. 5000,10000,20000,50000,100000,200000

Outputs (--outdir; schemas in docs/CONTRACT.md mge_clusters/)
  mge_clusters.tsv         one row per element: cluster, representative, length bin, AMR genes
  mge_cluster_summary.tsv  one row per cluster: size, genome prevalence, lengths, AMR carriage, conjugative plasmids
  mge_length_bins.tsv      one row per element class x length bin: elements, genomes, clusters, AMR carriage

Cluster ids: PTU_<n> (plasmids, IMG/PR-style plasmid taxonomic units) and vOTU_<n> (viruses and proviruses,
MIUViG), numbered by decreasing genome prevalence. The representative is vclust's (the longest sequence).
Elements shorter than the clustering minimum, or in an unclustered group, have an empty cluster.
"""
import argparse
import csv
import os
import statistics
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from collate_genomad import is_conjugative  # noqa: E402  (same rule as n_conjugative_plasmids)

PREFIX = {"plasmid": "PTU_", "virus": "vOTU_"}
GROUP = {"plasmid": "plasmid", "virus": "virus", "provirus": "virus"}
CLASSES = ["plasmid", "provirus", "virus"]


def read_tsv(path):
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return []
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def kb(x):
    v = x / 1000
    return f"{v:g}"


def make_bins(spec):
    """[(label, lo, hi)] from breakpoints; hi = None for the open last bin."""
    bp = sorted({int(float(x)) for x in str(spec).replace(";", ",").split(",") if str(x).strip()})
    if not bp:
        return [("all", 0, None)]
    bins = [(f"<{kb(bp[0])} kb", 0, bp[0])]
    bins += [(f"{kb(lo)}-{kb(hi)} kb", lo, hi) for lo, hi in zip(bp, bp[1:])]
    bins.append((f">={kb(bp[-1])} kb", bp[-1], None))
    return bins


def bin_of(length, bins):
    if length is None:
        return ""
    for label, lo, hi in bins:
        if length >= lo and (hi is None or length < hi):
            return label
    return ""


def to_int(x):
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return None


def top(counter, k=10):
    return ";".join(f"{g}:{n}" for g, n in sorted(counter.items(), key=lambda t: (-t[1], t[0]))[:k])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--elements", required=True)
    ap.add_argument("--genomad-summary", default="")
    ap.add_argument("--ids", default="")
    ap.add_argument("--clusters", nargs="*", default=[])
    ap.add_argument("--locations", default="")
    ap.add_argument("--bins", default="5000,10000,20000,50000,100000,200000")
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args(argv)
    bins = make_bins(a.bins)

    elements = [e for e in read_tsv(a.elements) if e.get("element_class") in GROUP]
    summ = read_tsv(a.genomad_summary)
    n_genomes = sum(1 for r in summ if (r.get("status") or "ok") == "ok") if summ else len({e["sample"] for e in elements})

    # AMRFinderPlus genes per element (amr_locations: element_id is set for hits on an MGE)
    amr = defaultdict(set)
    for r in read_tsv(a.locations):
        if r.get("element_id") and (r.get("tool") or "AMRFinderPlus").lower() in ("amrfinderplus", "amrfinder"):
            amr[(r["sample"], r["element_id"])].add(r.get("gene") or r.get("gene_key") or "")

    # vclust clusters -> (sample, element_id) -> (group, raw cluster, representative seq_id)
    ids = {r["seq_id"]: r for r in read_tsv(a.ids)}
    clustered_groups, raw = set(), {}
    for spec in a.clusters:
        g, _, path = spec.partition("=")
        rows = read_tsv(path)
        if not path or not os.path.exists(path):
            continue
        clustered_groups.add(g)
        first = {}
        for r in rows:                          # vclust: the first object of each cluster is its representative
            c = r.get("cluster")
            first.setdefault(c, r["object"])
            m = ids.get(r["object"])
            if m:
                raw[(m["sample"], m["element_id"])] = (g, c, first[c])
    # number clusters by genome prevalence (desc), then size, then raw id
    members = defaultdict(list)
    for key, (g, c, _rep) in raw.items():
        members[(g, c)].append(key)
    order = sorted(members, key=lambda gc: (gc[0], -len({s for s, _ in members[gc]}), -len(members[gc]), int(gc[1]) if str(gc[1]).isdigit() else 0))
    name, counter = {}, Counter()
    for g, c in order:
        counter[g] += 1
        name[(g, c)] = f"{PREFIX.get(g, g + '_')}{counter[g]:05d}"

    by_key = {(e["sample"], e["element_id"]): e for e in elements}
    rows = []
    for e in elements:
        key = (e["sample"], e["element_id"])
        length = to_int(e.get("length"))
        g, c, rep = raw.get(key, (GROUP[e["element_class"]], None, None))
        cl = name.get((g, c), "") if c is not None else ""
        rep_m = ids.get(rep) if rep else None
        mem = members.get((g, c), []) if c is not None else []
        rows.append({"sample": e["sample"], "element_id": e["element_id"], "element_class": e["element_class"],
                     "group": g, "length": length if length is not None else "", "length_bin": bin_of(length, bins),
                     "cluster": cl, "representative": f"{rep_m['sample']}|{rep_m['element_id']}" if rep_m else "",
                     "cluster_size": len(mem) if cl else "", "cluster_genomes": len({s for s, _ in mem}) if cl else "",
                     "conjugative": "true" if e["element_class"] == "plasmid" and is_conjugative(e.get("conjugation_genes") or "") else "false",
                     "amr_genes": ";".join(sorted(amr.get(key, ())))})

    os.makedirs(a.outdir, exist_ok=True)
    cols = ["sample", "element_id", "element_class", "group", "length", "length_bin", "cluster", "representative",
            "cluster_size", "cluster_genomes", "conjugative", "amr_genes"]
    write(os.path.join(a.outdir, "mge_clusters.tsv"), cols, rows)

    # ---- per cluster
    per = defaultdict(list)
    for r in rows:
        if r["cluster"]:
            per[r["cluster"]].append(r)
    crows = []
    for cl, rs in per.items():
        lens = [r["length"] for r in rs if r["length"] != ""]
        genomes = {r["sample"] for r in rs}
        rep = rs[0]["representative"]
        rep_len = to_int(by_key.get(tuple(rep.split("|", 1)), {}).get("length"))
        genes = Counter(g for r in rs for g in r["amr_genes"].split(";") if g)
        n_amr = sum(1 for r in rs if r["amr_genes"])
        crows.append({"cluster": cl, "group": rs[0]["group"], "n_elements": len(rs), "n_genomes": len(genomes),
                      "pct_genomes": f"{100 * len(genomes) / n_genomes:.2f}" if n_genomes else "",
                      "representative": rep, "representative_length": rep_len if rep_len is not None else "",
                      "length_bin": bin_of(rep_len if rep_len is not None else (int(statistics.median(lens)) if lens else None), bins),
                      "median_length": int(statistics.median(lens)) if lens else "",
                      "min_length": min(lens) if lens else "", "max_length": max(lens) if lens else "",
                      "element_classes": ";".join(f"{k}:{v}" for k, v in sorted(Counter(r["element_class"] for r in rs).items())),
                      "n_elements_amr": n_amr, "pct_elements_amr": f"{100 * n_amr / len(rs):.2f}",
                      "amr_genes": top(genes), "n_conjugative": sum(r["conjugative"] == "true" for r in rs)})
    crows.sort(key=lambda r: (r["group"], r["cluster"]))
    write(os.path.join(a.outdir, "mge_cluster_summary.tsv"),
          ["cluster", "group", "n_elements", "n_genomes", "pct_genomes", "representative", "representative_length",
           "length_bin", "median_length", "min_length", "max_length", "element_classes", "n_elements_amr",
           "pct_elements_amr", "amr_genes", "n_conjugative"], crows)

    # ---- per element class x length bin
    brows = []
    for cls in CLASSES:
        for label, lo, hi in bins:
            rs = [r for r in rows if r["element_class"] == cls and r["length_bin"] == label]
            lens = [r["length"] for r in rs if r["length"] != ""]
            genomes = {r["sample"] for r in rs}
            clusters = Counter(r["cluster"] for r in rs if r["cluster"])
            genes = Counter(g for r in rs for g in r["amr_genes"].split(";") if g)
            n_amr = sum(1 for r in rs if r["amr_genes"])
            unclustered = GROUP[cls] not in clustered_groups
            brows.append({"element_class": cls, "length_bin": label, "bin_min": lo, "bin_max": hi if hi is not None else "",
                          "n_elements": len(rs), "n_genomes": len(genomes),
                          "pct_genomes": f"{100 * len(genomes) / n_genomes:.2f}" if n_genomes else "",
                          "median_length": int(statistics.median(lens)) if lens else "",
                          "n_clusters": "" if unclustered else len(clusters),
                          "n_singleton_clusters": "" if unclustered else sum(1 for c in clusters if len(per[c]) == 1),
                          "n_elements_amr": n_amr, "pct_elements_amr": f"{100 * n_amr / len(rs):.2f}" if rs else "",
                          "top_amr_genes": top(genes, 5),
                          "n_conjugative": sum(r["conjugative"] == "true" for r in rs) if cls == "plasmid" else ""})
    write(os.path.join(a.outdir, "mge_length_bins.tsv"),
          ["element_class", "length_bin", "bin_min", "bin_max", "n_elements", "n_genomes", "pct_genomes",
           "median_length", "n_clusters", "n_singleton_clusters", "n_elements_amr", "pct_elements_amr",
           "top_amr_genes", "n_conjugative"], brows)
    print(f"[mge_clusters] {len(rows)} elements, {len(crows)} clusters "
          f"({', '.join(f'{g}: {counter[g]}' for g in sorted(counter)) or 'none'}), {n_genomes} genomes; "
          f"unclustered groups: {', '.join(sorted(set(PREFIX) - clustered_groups)) or 'none'}", file=sys.stderr)


def write(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
