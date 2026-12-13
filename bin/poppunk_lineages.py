#!/usr/bin/env python3
"""poppunk_lineages.py - standardise PopPUNK output for one species into lineages.csv
columns: sample,species,species_key,poppunk_cluster,external_scheme,external_cluster,mode

PopPUNK sanitises sample names in its own outputs: every run of non-alphanumeric characters becomes '_', so the
assembly accession GCA_013323275.1 comes back as GCA_013323275_1. Matching the cluster table to our sample ids by
exact name therefore loses every genome. Names are matched exactly first, then on the sanitised form.
"""
import argparse, csv, os, re
from collections import defaultdict


def norm(name):
    """PopPUNK's sample-name form: runs of non-alphanumeric characters replaced by '_'."""
    return re.sub(r"[^A-Za-z0-9]+", "_", name or "").strip("_")


def index(pairs):
    """{name: value} from (name, value) pairs, plus a sanitised-name index without ambiguous keys."""
    exact = {n: v for n, v in pairs}
    by_norm = defaultdict(set)
    for n in exact:
        by_norm[norm(n)].add(n)
    fuzzy = {k: exact[next(iter(v))] for k, v in by_norm.items() if len(v) == 1}
    return exact, fuzzy


def lookup(sample, exact, fuzzy):
    """Value for `sample`: exact name first, else PopPUNK's sanitised name; '' when neither matches."""
    if sample in exact:
        return exact[sample]
    return fuzzy.get(norm(sample), "")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--clusters", required=True)
    ap.add_argument("--external", default="")
    ap.add_argument("--species", required=True)
    ap.add_argument("--species-key", required=True)
    ap.add_argument("--mode", required=True)
    ap.add_argument("--samples", required=True, help="qfile/rfile: sample<TAB>path (restricts output to our genomes)")
    a = ap.parse_args(argv)
    with open(a.samples) as fh:
        ours = {l.split("\t")[0] for l in fh if l.strip()}
    with open(a.clusters, newline="") as fh:
        pp_exact, pp_fuzzy = index((r["Taxon"], r["Cluster"]) for r in csv.DictReader(fh))
    ext_exact, ext_fuzzy, scheme = {}, {}, ""
    if a.external and os.path.exists(a.external) and os.path.getsize(a.external) > 0:
        with open(a.external, newline="") as fh:
            rd = csv.reader(fh)
            hdr = next(rd)
            scheme = hdr[1] if len(hdr) > 1 else "EXT"
            ext_exact, ext_fuzzy = index((row[0], row[1]) for row in rd if len(row) > 1)
    matched = 0
    with open("lineages.csv", "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["sample", "species", "species_key", "poppunk_cluster", "external_scheme", "external_cluster", "mode"])
        for s in sorted(ours):
            cluster = lookup(s, pp_exact, pp_fuzzy)
            matched += bool(cluster)
            e = lookup(s, ext_exact, ext_fuzzy)
            if e.upper() in ("NA", "NAN", "NONE"):
                e = ""
            w.writerow([s, a.species, a.species_key, cluster, scheme if e else "", e, a.mode])
    print(f"[poppunk_lineages] {matched} of {len(ours)} genomes matched a PopPUNK cluster "
          f"({len(pp_exact)} in {os.path.basename(a.clusters)})")
    if ours and not matched:
        raise SystemExit("[poppunk_lineages] no genome matched a PopPUNK cluster: check the sample names in "
                         f"{os.path.basename(a.clusters)}")


if __name__ == "__main__":
    main()
