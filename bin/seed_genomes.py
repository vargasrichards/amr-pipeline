#!/usr/bin/env python3
"""
seed_genomes.py - prepare the persistent genome store for `fetch_genomes.py download`.

For every downloadable row of resolution.tsv (status ok/replaced) look for an already-downloaded
<requested>.fna.gz in --seed-dirs (e.g. genomes from a previous run). Seeded genomes are NOT copied;
they are referenced by absolute path. All other rows are written to <store>/resolution.tsv, which is
the work list that `fetch_genomes.py download <store> --shard i --nshards N` consumes.

Only rows whose status is in --seed-statuses are seeded (default: ok = exact accession match), because a
file from an older run for a `replaced` accession may hold a different assembly version.
<store>/resolution.tsv is rewritten only when its content changes, so the downloader's own resume
(status/shard_XXXX.tsv) keeps working across pipeline launches.
"""
import argparse, csv, os, sys

def is_gzip(p):
    try:
        with open(p, "rb") as fh:
            return fh.read(2) == b"\x1f\x8b"
    except OSError:
        return False

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--resolution", required=True)
    ap.add_argument("--store", required=True)
    ap.add_argument("--seed-dirs", default="", help="comma-separated directories holding <requested>.fna.gz")
    ap.add_argument("--seed-statuses", default="ok", help="comma list of resolution statuses that may be seeded (ok, replaced)")
    a = ap.parse_args()

    with open(a.resolution, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        cols = [c.strip() for c in rd.fieldnames]
        rows = [{k.strip(): (v or "").strip() for k, v in r.items()} for r in rd]
    dirs = [d.strip() for d in a.seed_dirs.split(",") if d.strip()]
    for d in dirs:
        if not os.path.isdir(d):
            sys.exit(f"[seed] seed dir does not exist: {d}")
    allowed = {s.strip() for s in a.seed_statuses.split(",") if s.strip()}

    seeded, todo, n_skip = [], [], 0
    for r in rows:
        if r["status"] not in ("ok", "replaced"):
            n_skip += 1
            continue
        hit = None
        if r["status"] in allowed:
            for d in dirs:
                p = os.path.join(d, r["requested"] + ".fna.gz")
                if os.path.isfile(p) and os.path.getsize(p) > 100 and is_gzip(p):
                    hit = os.path.abspath(p)
                    break
        if hit:
            seeded.append((r["requested"], hit))
        else:
            todo.append(r)

    os.makedirs(a.store, exist_ok=True)
    target = os.path.join(a.store, "resolution.tsv")
    tmp = target + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in todo:
            w.writerow(r)
    if os.path.exists(target) and open(target, "rb").read() == open(tmp, "rb").read():
        os.remove(tmp)                      # unchanged: keep mtime, downloader resume state stays valid
    else:
        os.replace(tmp, target)

    with open("seeded.tsv", "w", newline="") as fh:
        fh.write("requested\tpath\n")
        for acc, p in seeded:
            fh.write(f"{acc}\t{p}\n")
    msg = (f"rows\t{len(rows)}\nnot_downloadable\t{n_skip}\nseeded\t{len(seeded)}\n"
           f"to_download\t{len(todo)}\nseed_dirs\t{','.join(dirs) or '-'}\nseed_statuses\t{','.join(sorted(allowed))}\n")
    open("prepare_summary.txt", "w").write(msg)
    sys.stderr.write(msg)

if __name__ == "__main__":
    main()
