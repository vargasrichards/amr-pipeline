#!/usr/bin/env python3
"""
pangwes_pairs.py - top PAN-GWES unitig pairs as a CONTRACT table (stdlib only).

Reads unitig_distance output (STEM.ud_0_based: POS1 POS2 MEAN_DISTANCE ARACNE MI COUNT SAMPLE_VARIANCE MIN MAX
MEDIAN, 0-based unitig ids), applies the filters of PAN-GWES's gwes_plot.r (distance defined, connected SGG count
>= --min-count, relative standard deviation <= --rsd-max), keeps the --max-pairs pairs with the highest MI and adds
both unitig sequences from STEM.unitigs.

  pangwes_pairs.py --ud STEM.ud_0_based --unitigs STEM.unitigs --n-sgg 375 --min-count 19 \
                   --species 'Genus species' --out STEM.gwes_pairs.tsv [--rsd-max 1] [--max-pairs 100000]
                   [--ld-distance 0] [--median]

Output columns: species, unitig1, unitig2, mi, aracne, connected_sgg, connected_frac, mean_distance,
median_distance, min_distance, max_distance, rsd, beyond_ld, unitig1_seq, unitig2_seq  (sorted by mi desc).
`median_distance` is empty when unitig_distance ran with --no-median-distance. `beyond_ld` is true when the
distance used (mean, or median with --median) is at least --ld-distance bp.
"""
import argparse
import csv
import heapq
import math


def rows(path):
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 9:
                continue
            yield f


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ud", required=True)
    ap.add_argument("--unitigs", required=True)
    ap.add_argument("--n-sgg", type=int, required=True)
    ap.add_argument("--min-count", type=int, default=0)
    ap.add_argument("--rsd-max", type=float, default=1.0)
    ap.add_argument("--max-pairs", type=int, default=100000)
    ap.add_argument("--ld-distance", type=int, default=0)
    ap.add_argument("--median", action="store_true", help="filter and flag on the median distance")
    ap.add_argument("--species", default="")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    heap, seq_no, n_in, n_pass = [], 0, 0, 0
    for f in rows(a.ud):
        n_in += 1
        u1, u2, mean, aracne, mi, count, var, mn, mx = f[:9]
        med = f[9] if len(f) > 9 else "-1"
        mean_i, med_i = int(float(mean)), int(float(med))
        dist = med_i if a.median else mean_i
        if dist <= 0 or mean_i <= 0:
            continue
        count_i = int(count)
        if count_i < a.min_count:
            continue
        rsd = math.sqrt(max(float(var), 0.0)) / mean_i
        if rsd > a.rsd_max:
            continue
        n_pass += 1
        item = (float(mi), -seq_no, (int(u1), int(u2), mi, aracne, count_i, mean_i, med_i, int(mn), int(mx), rsd, dist))
        seq_no += 1
        if a.max_pairs <= 0 or len(heap) < a.max_pairs:
            heapq.heappush(heap, item)
        elif item > heap[0]:
            heapq.heapreplace(heap, item)

    top = sorted(heap, reverse=True)
    need = {x[2][0] for x in top} | {x[2][1] for x in top}
    seqs = {}
    with open(a.unitigs) as fh:
        for i, line in enumerate(fh):     # unitig_distance assumes ids 0,1,2,... in file order
            if i in need:
                parts = line.split()
                seqs[i] = parts[1] if len(parts) > 1 else ""

    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["species", "unitig1", "unitig2", "mi", "aracne", "connected_sgg", "connected_frac",
                    "mean_distance", "median_distance", "min_distance", "max_distance", "rsd", "beyond_ld",
                    "unitig1_seq", "unitig2_seq"])
        for _mi, _s, (u1, u2, mi, aracne, cnt, mean_i, med_i, mn, mx, rsd, dist) in top:
            w.writerow([a.species, u1, u2, mi, "true" if aracne == "1" else "false", cnt,
                        f"{cnt / a.n_sgg:.4f}" if a.n_sgg else "", mean_i, med_i if med_i >= 0 else "",
                        mn, mx, f"{rsd:.4f}", "true" if dist >= a.ld_distance else "false",
                        seqs.get(u1, ""), seqs.get(u2, "")])
    print(f"{n_in} pairs read, {n_pass} pass the filters, {len(top)} written")


if __name__ == "__main__":
    main()
