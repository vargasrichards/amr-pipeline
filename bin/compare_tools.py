#!/usr/bin/env python3
"""Compare RGI and AMRFinderPlus calls on the same genomes (CONTRACT compare/).

Inputs
  --amrfinder-hits / --rgi-hits          standardised hits tables (only passes_filter == true rows are used)
  --amrfinder-presence / --rgi-presence  presence matrices; the genome set is the samples present in BOTH
                                         (so genomes with no hits count as 'neither')
Outputs (in --outdir)
  gene_concordance.tsv   gene_key, rgi_names, amrfinder_names, n_both, n_rgi_only, n_amrfinder_only, n_neither, kappa
                         (gene level via gene_key: aliases from assets/gene_aliases.tsv are already applied, point
                         mutations collapse to their gene)
  class_concordance.tsv  drug_class, n_both, n_rgi_only, n_amrfinder_only, n_neither, n_genomes, agreement_pct, kappa
                         (harmonised classes)
  discordant_calls.tsv   sample, gene_key, called_by, rgi_name, amrfinder_name, contig, start, end: one row per hit of
                         the calling tool, for every (sample, gene_key) called by only one tool.  Known real
                         discordances (e.g. pneumococcal mef(E) vs mef(A)/msr(D)) are reported, not hidden.
kappa is empty when undefined (both tools constant over all genomes).
"""
import argparse
import collections
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import amrlib as L  # noqa: E402  (bin/amrlib.py)


def parse_args(argv=None):
    """Command-line interface."""
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("amrfinder-hits", "rgi-hits", "amrfinder-presence", "rgi-presence"):
        p.add_argument(f"--{x}", required=True)
    p.add_argument("--outdir", default=".")
    return p.parse_args(argv)


def matrix_samples(path):
    """Sample column of a presence matrix, in file order."""
    return [r["sample"] for r in L.read_tsv(path)]


def passing(path, genomes):
    """Passing hits restricted to the shared genome set."""
    return [h for h in L.read_tsv(path) if h.get("passes_filter") == "true" and h["sample"] in genomes]


def sets_by(hits, field):
    """{feature: set(samples)}; for drug_class each ';' label is a feature."""
    d = collections.defaultdict(set)
    for h in hits:
        feats = [x for x in h["drug_class"].split(";") if x] if field == "drug_class" else [h[field]]
        for f in feats:
            if f:
                d[f].add(h["sample"])
    return d


def counts(r, a, n):
    """(both, rgi_only, amrfinder_only, neither)."""
    both = len(r & a)
    return both, len(r - a), len(a - r), n - both - len(r - a) - len(a - r)


def fmt_kappa(k):
    """Kappa rounded to 4 decimals, '' if undefined."""
    return "" if k is None else round(k, 4)


def main(argv=None):
    """Compute gene- and class-level concordance and list discordant calls."""
    a = parse_args(argv)
    os.makedirs(a.outdir, exist_ok=True)
    sa, sr = matrix_samples(a.amrfinder_presence), matrix_samples(a.rgi_presence)
    genomes = [s for s in sa if s in set(sr)]
    G, n = set(genomes), len(genomes)
    A, R = passing(a.amrfinder_hits, G), passing(a.rgi_hits, G)

    ga, gr = sets_by(A, "gene_key"), sets_by(R, "gene_key")
    names = collections.defaultdict(set)
    for h in A:
        names[("amr", h["gene_key"])].add(h["gene"])
    for h in R:
        names[("rgi", h["gene_key"])].add(h["gene"])
    gene_rows = []
    for k in sorted(set(ga) | set(gr)):
        b, ro, ao, nn = counts(gr.get(k, set()), ga.get(k, set()), n)
        gene_rows.append({"gene_key": k, "rgi_names": ";".join(sorted(names[("rgi", k)])),
                          "amrfinder_names": ";".join(sorted(names[("amr", k)])), "n_both": b, "n_rgi_only": ro,
                          "n_amrfinder_only": ao, "n_neither": nn, "kappa": fmt_kappa(L.cohen_kappa(b, ro, ao, nn))})
    gene_rows.sort(key=lambda r: (-(r["n_both"] + r["n_rgi_only"] + r["n_amrfinder_only"]), r["gene_key"]))
    L.write_tsv(os.path.join(a.outdir, "gene_concordance.tsv"),
                ["gene_key", "rgi_names", "amrfinder_names", "n_both", "n_rgi_only", "n_amrfinder_only", "n_neither",
                 "kappa"], gene_rows)

    ca, cr = sets_by(A, "drug_class"), sets_by(R, "drug_class")
    class_rows = []
    for c in L.class_sort(set(ca) | set(cr)):
        b, ro, ao, nn = counts(cr.get(c, set()), ca.get(c, set()), n)
        class_rows.append({"drug_class": c, "n_both": b, "n_rgi_only": ro, "n_amrfinder_only": ao, "n_neither": nn,
                           "n_genomes": n, "agreement_pct": round(100 * (b + nn) / n, 2) if n else "",
                           "kappa": fmt_kappa(L.cohen_kappa(b, ro, ao, nn))})
    L.write_tsv(os.path.join(a.outdir, "class_concordance.tsv"),
                ["drug_class", "n_both", "n_rgi_only", "n_amrfinder_only", "n_neither", "n_genomes", "agreement_pct",
                 "kappa"], class_rows)

    dis = []
    for tool, hits, other in (("RGI", R, ga), ("AMRFinderPlus", A, gr)):
        for h in hits:
            if h["sample"] not in other.get(h["gene_key"], set()):
                dis.append({"sample": h["sample"], "gene_key": h["gene_key"], "called_by": tool,
                            "rgi_name": h["gene"] if tool == "RGI" else "",
                            "amrfinder_name": h["gene"] if tool == "AMRFinderPlus" else "",
                            "contig": h["contig"], "start": h["start"], "end": h["end"]})
    dis.sort(key=lambda r: (r["sample"], r["gene_key"], r["called_by"], r["contig"], L.num(r["start"], 0)))
    L.write_tsv(os.path.join(a.outdir, "discordant_calls.tsv"),
                ["sample", "gene_key", "called_by", "rgi_name", "amrfinder_name", "contig", "start", "end"], dis)
    L.log(f"[compare_tools] genomes {n}; gene keys {len(gene_rows)}; classes {len(class_rows)}; "
          f"discordant hits {len(dis)}")


if __name__ == "__main__":
    main()
