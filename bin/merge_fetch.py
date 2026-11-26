#!/usr/bin/env python3
"""
merge_fetch.py - build one genome manifest from resolution.tsv + seeded genomes + the download store.

Writes genome_manifest.tsv (one row per requested accession) with columns
  requested status resolved resolution organism assembly_level source fna_path download_error
where source is one of: seeded, downloaded, download_failed, download_pending, not_downloadable.
Only rows with a non-empty fna_path continue into QC.
"""
import argparse, csv, os, sys
from collections import Counter

def read_tsv(p):
    with open(p, newline="") as fh:
        return [{k.strip(): (v or "").strip() for k, v in r.items()} for r in csv.DictReader(fh, delimiter="\t")]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resolution", required=True, help="FULL resolution.tsv (not the store work list)")
    ap.add_argument("--seeded", required=True)
    ap.add_argument("--store", required=True)
    ap.add_argument("--fail-on-missing", action="store_true")
    a = ap.parse_args()

    res = read_tsv(a.resolution)
    seeded = {r["requested"]: r["path"] for r in read_tsv(a.seeded)}
    status = {}
    sd = os.path.join(a.store, "status")
    if os.path.isdir(sd):
        for f in sorted(os.listdir(sd)):
            if f.endswith(".tsv"):
                for r in read_tsv(os.path.join(sd, f)):
                    # a later 'ok' must not be overwritten by an older failure from another shard layout
                    if r["requested"] not in status or r.get("download") == "ok":
                        status[r["requested"]] = r
    cols = ["requested", "status", "resolved", "resolution", "organism", "assembly_level",
            "source", "fna_path", "download_error"]
    cnt, fails = Counter(), []
    with open("genome_manifest.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in res:
            acc = r["requested"]
            out = dict(r, source="", fna_path="", download_error="")
            if r["status"] not in ("ok", "replaced"):
                out["source"] = "not_downloadable"
            elif acc in seeded:
                out.update(source="seeded", fna_path=seeded[acc])
            else:
                st = status.get(acc)
                fp = os.path.abspath(os.path.join(a.store, "genomes", acc + ".fna.gz"))
                if st and st.get("download") == "ok" and os.path.isfile(fp):
                    out.update(source="downloaded", fna_path=fp)
                elif st:
                    out.update(source="download_failed", download_error=st.get("error", ""))
                    fails.append(out)
                else:
                    out["source"] = "download_pending"
                    fails.append(out)
            cnt[out["source"]] += 1
            w.writerow(out)
    with open("download_failures.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in fails:
            w.writerow(r)
    summ = "".join(f"{k}\t{v}\n" for k, v in sorted(cnt.items()))
    summ += f"genomes_entering_qc\t{cnt['seeded'] + cnt['downloaded']}\n"
    open("fetch_summary.txt", "w").write(summ)
    sys.stderr.write(summ)
    if fails:
        sys.stderr.write(f"[merge] WARNING {len(fails)} downloadable genomes are missing (see download_failures.tsv); "
                         "re-launch with -resume to retry only those.\n")
        if a.fail_on_missing:
            sys.exit(1)

if __name__ == "__main__":
    main()
