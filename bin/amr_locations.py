#!/usr/bin/env python3
"""Locate passing AMR hits on chromosome, plasmid, provirus or virus contigs (CONTRACT mge_amr/amr_locations.tsv).

Inputs
  --amrfinder-hits FILE    amrfinder/amrfinder_hits.tsv (only passes_filter == true rows are located)
  --rgi-hits FILE          rgi/rgi_hits.tsv (optional; rows tagged tool = RGI)
  --elements FILE          genomad/genomad_elements.tsv
  --genomad-summary FILE   genomad/genomad_genome_summary.tsv; genomes whose geNomad status is not 'ok' (or that
                           are absent) are skipped, because "no element" would wrongly mean "chromosome".
Output
  --out FILE               amr_locations.tsv: sample, tool, gene, gene_key, drug_class, contig, start, end,
                           location, element_id

Rules (same as mobile/analysis/plot_mobile_elements.R):
  1. hit overlapping a provirus interval on its contig      -> provirus (element = largest overlap)
  2. hit on a contig that geNomad called plasmid / virus    -> plasmid / virus (element = that contig)
  3. otherwise                                              -> chromosome (= not on a detected MGE)
"""
import argparse
import collections
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import amrlib as L  # noqa: E402  (bin/amrlib.py)

COLS = ["sample", "tool", "gene", "gene_key", "drug_class", "contig", "start", "end", "location", "element_id"]


def parse_args(argv=None):
    """Command-line interface."""
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--amrfinder-hits", required=True)
    p.add_argument("--rgi-hits")
    p.add_argument("--elements", required=True)
    p.add_argument("--genomad-summary", required=True)
    p.add_argument("--out", default="amr_locations.tsv")
    return p.parse_args(argv)


def index_elements(rows):
    """(whole-contig {(sample, contig): (class, id)}, proviruses {(sample, contig): [(start, end, id)]})."""
    whole, prov = {}, collections.defaultdict(list)
    for e in rows:
        key = (e["sample"], e["contig"])
        if e["element_class"] == "provirus":
            s, t = L.num(e["start"]), L.num(e["end"])
            if s is not None and t is not None:
                prov[key].append((int(s), int(t), e["element_id"]))
        else:
            whole[key] = (e["element_class"], e["element_id"])
    return whole, prov


def locate(hit, whole, prov):
    """(location, element_id) for one hit."""
    key = (hit["sample"], hit["contig"])
    s, t = L.num(hit["start"]), L.num(hit["end"])
    if s is not None and t is not None:
        lo, hi = min(s, t), max(s, t)
        best = max(((min(hi, pe) - max(lo, ps) + 1, pid) for ps, pe, pid in prov.get(key, [])
                    if lo <= pe and hi >= ps), default=None)
        if best:
            return "provirus", best[1]
    if key in whole:
        return whole[key]
    return "chromosome", ""


def main(argv=None):
    """Read hits and elements; write amr_locations.tsv."""
    a = parse_args(argv)
    ok = {r["sample"] for r in L.read_tsv(a.genomad_summary) if r.get("status") == "ok"}
    whole, prov = index_elements(L.read_tsv(a.elements))
    hits = L.read_tsv(a.amrfinder_hits) + (L.read_tsv(a.rgi_hits) if a.rgi_hits else [])
    out, skipped = [], collections.Counter()
    for h in hits:
        if h.get("passes_filter") != "true":
            continue
        if h["sample"] not in ok:
            skipped[h["sample"]] += 1
            continue
        loc, eid = locate(h, whole, prov)
        out.append({**{c: h.get(c, "") for c in COLS}, "location": loc, "element_id": eid})
    L.write_tsv(a.out, COLS, out)
    by = collections.Counter((r["tool"], r["location"]) for r in out)
    L.log(f"[amr_locations] located {len(out)} hits: " + ", ".join(f"{t}/{l}={n}" for (t, l), n in sorted(by.items()))
          + (f"; skipped {sum(skipped.values())} hits in {len(skipped)} genomes without an ok geNomad result"
             if skipped else ""))


if __name__ == "__main__":
    main()
