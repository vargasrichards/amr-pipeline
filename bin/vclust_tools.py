#!/usr/bin/env python3
"""
vclust_tools.py - helpers around vclust for the MGE clustering step (stdlib only).

  kmer-ani   k-mer-only mode: turn the vclust prefilter matrix (Kmer-db identities) into the tables that
             `vclust cluster` reads, so clustering runs without the LZ-ANI alignment step.
               --fltr FLTR.txt --fasta NR.fna --out ANI.tsv --ids ANI.ids.tsv
             The prefilter file is a sparse lower-triangular matrix: a header line '<kmer info> ,id1,id2,...'
             then one row per sequence 'idN,j:ident,...' where j is the 1-based column of an earlier sequence
             and ident is the k-mer identity over the shorter sequence (containment-like, so robust to length
             differences). Approximations written for every pair (both directions):
               ani            = k-mer identity (vclust docs: higher than alignment ANI)
               qcov / rcov    = min(1, other length / own length): the shorter sequence counted as fully covered
               gani           = ani * qcov;  tani = ani * (Lq*qcov + Lr*rcov) / (Lq + Lr)
               len_ratio      = shorter / longer length;  num_alns = 1
  expand     give every sequence removed by `vclust deduplicate` the cluster of its retained copy.
               --clusters RAW.tsv --duplicates NR.fna.duplicates.txt --out CLUSTERS.tsv
             The duplicates file lists '<retained> +dup1 -dup2 ...' per line; the cluster table is vclust's
             'object<TAB>cluster'. The retained copy stays first in its cluster (it is the representative only
             if vclust chose it).
"""
import argparse
import csv
import os
import sys


def fasta_lengths(path):
    """[(id, length)] in file order; id = first word of the header."""
    out, name, n = [], None, 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out.append((name, n))
                name, n = (line[1:].split() or [""])[0], 0
            else:
                n += len(line.strip())
    if name is not None:
        out.append((name, n))
    return out


def kmer_ani(fltr, fasta, out, ids_out):
    seqs = fasta_lengths(fasta)
    idx = {s: i for i, (s, _) in enumerate(seqs)}
    length = dict(seqs)
    with open(ids_out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["id", "seq_len", "no_parts"])
        w.writerows([s, n, 1] for s, n in seqs)
    pairs = 0
    with open(fltr) as fh, open(out, "w", newline="") as fo:
        w = csv.writer(fo, delimiter="\t", lineterminator="\n")
        w.writerow(["qidx", "ridx", "query", "reference", "tani", "gani", "ani", "qcov", "rcov", "num_alns", "len_ratio"])
        cols = [c for c in fh.readline().rstrip("\r\n").split(",")[1:] if c]
        for line in fh:
            f = line.rstrip("\r\n").split(",")
            a = f[0]
            for cell in f[1:]:
                if not cell:
                    continue
                j, _, v = cell.partition(":")
                b = cols[int(j) - 1]
                ident = float(v)
                for q, r in ((a, b), (b, a)):
                    lq, lr = length[q], length[r]
                    qcov, rcov = min(1.0, lr / lq), min(1.0, lq / lr)
                    w.writerow([idx[q], idx[r], q, r, f"{ident * (lq * qcov + lr * rcov) / (lq + lr):.6f}",
                                f"{ident * qcov:.6f}", f"{ident:.6f}", f"{qcov:.6f}", f"{rcov:.6f}", 1,
                                f"{min(lq, lr) / max(lq, lr):.6f}"])
                pairs += 1
    print(f"[vclust_tools] k-mer mode: {pairs} pairs from the prefilter, {len(seqs)} sequences", file=sys.stderr)


def expand(clusters, duplicates, out):
    dup = {}
    if duplicates and os.path.exists(duplicates):
        with open(duplicates) as fh:
            for line in fh:
                f = line.split()
                if len(f) > 1:
                    dup[f[0]] = [x.lstrip("+-") for x in f[1:]]
    n_in = n_out = 0
    with open(clusters, newline="") as fh, open(out, "w", newline="") as fo:
        r = csv.reader(fh, delimiter="\t")
        w = csv.writer(fo, delimiter="\t", lineterminator="\n")
        w.writerow(next(r))
        rows = list(r)
        for obj, cl in rows:                      # keep vclust's order: representatives first in each cluster
            w.writerow([obj, cl]); n_in += 1; n_out += 1
        for obj, cl in rows:
            for d in dup.get(obj, []):
                w.writerow([d, cl]); n_out += 1
    print(f"[vclust_tools] {n_in} clustered sequences expanded to {n_out} with their identical copies", file=sys.stderr)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    k = sub.add_parser("kmer-ani")
    k.add_argument("--fltr", required=True); k.add_argument("--fasta", required=True)
    k.add_argument("--out", required=True); k.add_argument("--ids", required=True)
    e = sub.add_parser("expand")
    e.add_argument("--clusters", required=True); e.add_argument("--duplicates", default="")
    e.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "kmer-ani":
        kmer_ani(a.fltr, a.fasta, a.out, a.ids)
    else:
        expand(a.clusters, a.duplicates, a.out)


if __name__ == "__main__":
    main()
