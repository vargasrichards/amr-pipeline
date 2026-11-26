#!/usr/bin/env python3
"""poppunk_lineages.py - standardise PopPUNK output for one species into lineages.csv
columns: sample,species,species_key,poppunk_cluster,external_scheme,external_cluster,mode"""
import argparse, csv, os

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--clusters", required=True)
    ap.add_argument("--external", default="")
    ap.add_argument("--species", required=True)
    ap.add_argument("--species-key", required=True)
    ap.add_argument("--mode", required=True)
    ap.add_argument("--samples", required=True, help="qfile/rfile: sample<TAB>path (restricts output to our genomes)")
    a = ap.parse_args()
    ours = {l.split("\t")[0] for l in open(a.samples) if l.strip()}
    pp = {}
    with open(a.clusters, newline="") as fh:
        for r in csv.DictReader(fh):
            pp[r["Taxon"]] = r["Cluster"]
    ext, scheme = {}, ""
    if a.external and os.path.exists(a.external) and os.path.getsize(a.external) > 0:
        with open(a.external, newline="") as fh:
            rd = csv.reader(fh)
            hdr = next(rd)
            scheme = hdr[1] if len(hdr) > 1 else "EXT"
            for row in rd:
                if len(row) > 1:
                    ext[row[0]] = row[1]
    with open("lineages.csv", "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["sample", "species", "species_key", "poppunk_cluster", "external_scheme", "external_cluster", "mode"])
        for s in sorted(ours):
            e = ext.get(s, "")
            if e.upper() in ("NA", "NAN", "NONE"):
                e = ""
            w.writerow([s, a.species, a.species_key, pp.get(s, ""), scheme if e else "", e, a.mode])

if __name__ == "__main__":
    main()
