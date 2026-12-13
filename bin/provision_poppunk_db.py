#!/usr/bin/env python3
"""
provision_poppunk_db.py - download, verify and unpack the published PopPUNK database for one species.

The database is chosen from assets/poppunk_db_catalogue.tsv (built from https://www.bacpop.org/poppunk-databases/
by poppunk_db_catalogue.py): the requested --flavour (refs = reference-only, the default and all that
poppunk_assign needs; full = all genomes), falling back to the other flavour when the page lists only one
(S. pneumoniae GPS is published as a single database), and the first listed --version unless one is given.

Download
  * aria2c when on PATH (8 parallel connections, resumable), otherwise a resumable HTTP(S) Range download in Python;
    --protocol ftp rewrites ftp.ebi.ac.uk links to ftp:// as the PopPUNK page suggests for large files.
  * the archive size is checked against the server's Content-Length before unpacking.
Unpack
  * tar with a parallel decompressor when available (pigz for .gz, lbzip2 for .bz2), else Python's tarfile.
  * archive layouts differ (files at the top level, one folder, or a deep absolute path), so the PopPUNK database
    folder is located after unpacking (the folder holding <prefix>_fit.* and *.h5) and moved to DEST/<prefix>/,
    because PopPUNK expects DB/<basename(DB)>.* files.
  * the GPSC-style external clusters CSV (when published) is saved as DEST/external_clusters.csv
    (always created; empty when the species has none).
  * DEST/poppunk_db.json records species, version, flavour, URLs, sizes, server dates and the PopPUNK folder name.

Usage
  provision_poppunk_db.py --species "Streptococcus pneumoniae" --dest /db/poppunk/Streptococcus_pneumoniae
                          [--catalogue assets/poppunk_db_catalogue.tsv] [--flavour refs|full] [--version v11]
                          [--threads 8] [--protocol https|ftp] [--keep-archive] [--list]
Exit status: 0 = provisioned (or already present), 2 = no published database for the species, 1 = failure.
"""
import argparse, csv, datetime as dt, json, os, re, shutil, subprocess, sys, tarfile, time, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_CATALOGUE = os.path.join(HERE, "..", "assets", "poppunk_db_catalogue.tsv")
CHUNK = 8 << 20


def log(msg):
    print(f"[provision_poppunk_db] {msg}", file=sys.stderr, flush=True)


def species_key(s):
    return re.sub(r"^_+|_+$", "", re.sub(r"[^A-Za-z0-9]+", "_", s or "")) or "unknown"


def choose(rows, species, flavour="refs", version=None):
    """Catalogue row for species (flavour preference with fallback, first listed version unless given)."""
    key = species_key(species)
    cand = [r for r in rows if r["species_key"].lower() == key.lower() and r.get("status", "") in ("", "200")]
    if version:
        cand = [r for r in cand if r["version"] == version]
    if not cand:
        return None
    first_version = cand[0]["version"]
    cand = [r for r in cand if r["version"] == first_version]
    pref = [r for r in cand if r["flavour"] == flavour]
    return (pref or cand)[0]


def http_head(url):
    if not url.startswith(("http://", "https://")):
        return None, ""
    for i in range(5):
        try:
            r = urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60)
            return int(r.headers.get("Content-Length") or 0) or None, r.headers.get("Last-Modified", "")
        except Exception as e:  # noqa: BLE001
            log(f"HEAD {url} failed ({e}); retry {i + 1}/5")
            time.sleep(5 * (i + 1))
    return None, ""


def download(url, out, threads, expected=None):
    """Resumable download to `out`; returns its size."""
    if expected and os.path.exists(out) and os.path.getsize(out) == expected and not os.path.exists(out + ".aria2"):
        log(f"archive already complete: {out}")
        return expected
    if shutil.which("aria2c") and not url.startswith("file://"):
        n = str(max(1, min(int(threads), 8)))
        cmd = ["aria2c", "--continue=true", "--max-connection-per-server", n, "--split", n, "--min-split-size", "64M",
               "--max-tries", "20", "--retry-wait", "15", "--timeout", "120", "--file-allocation", "none",
               "--console-log-level", "warn", "--summary-interval", "60", "--auto-file-renaming=false",
               "--allow-overwrite=true", "--dir", os.path.dirname(os.path.abspath(out)), "--out", os.path.basename(out),
               url]
        log(" ".join(cmd))
        subprocess.run(cmd, check=True)
        return os.path.getsize(out)
    for attempt in range(1, 21):
        have = os.path.getsize(out) if os.path.exists(out) else 0
        if expected and have == expected:
            break
        req = urllib.request.Request(url, headers={"Range": f"bytes={have}-"} if have else {})
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                resumed = have and getattr(r, "status", 200) == 206
                mode = "ab" if resumed else "wb"
                done, step = (have if resumed else 0), (expected or 0) // 20 or (1 << 30)
                mark = done + step
                with open(out, mode) as fh:
                    while True:
                        b = r.read(CHUNK)
                        if not b:
                            break
                        fh.write(b)
                        done += len(b)
                        if done >= mark:
                            log(f"{done / 1e9:.2f} GB" + (f" / {expected / 1e9:.2f} GB" if expected else ""))
                            mark += step
            if not expected or os.path.getsize(out) == expected:
                break
        except Exception as e:  # noqa: BLE001
            log(f"download interrupted ({e}); resuming, attempt {attempt}/20")
            time.sleep(min(60, 5 * attempt))
    return os.path.getsize(out)


def extract(archive, into, threads):
    """Unpack a published database archive, using a parallel decompressor when one is installed.

    The decompressor is piped into tar rather than passed with tar's -I: that option is GNU-only, and the tar on
    macOS/BSD reads it as an inclusion pattern.
    """
    os.makedirs(into, exist_ok=True)
    tool = None
    if archive.endswith((".tar.gz", ".tgz")) and shutil.which("pigz"):
        tool = ["pigz", "-dc", "-p", str(threads)]
    elif archive.endswith(".tar.bz2") and shutil.which("lbzip2"):
        tool = ["lbzip2", "-dc", "-n", str(threads)]
    if shutil.which("tar"):
        if tool is None:
            cmd = ["tar", "--no-same-owner", "-xf", archive, "-C", into]
            log(" ".join(cmd))
            subprocess.run(cmd, check=True)
            return
        log(" ".join(tool) + f" {archive} | tar --no-same-owner -xf - -C {into}")
        with open(archive, "rb") as fh:
            dec = subprocess.Popen(tool, stdin=fh, stdout=subprocess.PIPE)
            try:
                subprocess.run(["tar", "--no-same-owner", "-xf", "-", "-C", into], stdin=dec.stdout, check=True)
            finally:
                dec.stdout.close()
                if dec.wait() != 0:
                    raise subprocess.CalledProcessError(dec.returncode, tool)
    else:
        with tarfile.open(archive) as tf:
            tf.extractall(into)  # noqa: S202 - trusted published archive


def find_db_dir(root):
    """(folder, prefix) of the PopPUNK database inside an unpacked archive."""
    hits = []
    for d, _dirs, files in os.walk(root):
        fits = [f for f in files if re.search(r"_fit\.(npz|pkl)$", f)]
        h5 = [f for f in files if f.endswith(".h5")]
        if fits and h5:
            base = os.path.basename(d)
            prefix = base if f"{base}.h5" in h5 or any(f.startswith(base + "_fit.") for f in fits) else \
                re.sub(r"_fit\.(npz|pkl)$", "", sorted(fits)[0])
            hits.append((d.count(os.sep), d, prefix))
    if not hits:
        raise SystemExit("[provision_poppunk_db] no PopPUNK database (*_fit.npz|pkl + *.h5) found in the archive")
    _, d, prefix = sorted(hits)[0]
    return d, prefix


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species", required=False)
    ap.add_argument("--dest")
    ap.add_argument("--catalogue", default=DEFAULT_CATALOGUE)
    ap.add_argument("--flavour", choices=["refs", "full"], default="refs")
    ap.add_argument("--version", default=None)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--protocol", choices=["https", "ftp"], default="https")
    ap.add_argument("--keep-archive", action="store_true")
    ap.add_argument("--list", action="store_true", help="print the species with a downloadable database and exit")
    a = ap.parse_args(argv)
    rows = list(csv.DictReader(open(a.catalogue), delimiter="\t"))
    if a.list:
        for r in rows:
            if r.get("status", "") in ("", "200"):
                print("\t".join([r["species"], r["version"], r["flavour"], r.get("size_bytes", "")]))
        return 0
    if not (a.species and a.dest):
        ap.error("--species and --dest are required")
    r = choose(rows, a.species, a.flavour, a.version)
    if r is None:
        log(f"no downloadable PopPUNK database for '{a.species}' in {a.catalogue}")
        return 2
    url = r["url"]
    if a.protocol == "ftp" and url.startswith(("http://ftp.ebi.ac.uk", "https://ftp.ebi.ac.uk")):
        url = re.sub(r"^https?://", "ftp://", url)
    os.makedirs(a.dest, exist_ok=True)
    meta_f = os.path.join(a.dest, "poppunk_db.json")
    if os.path.exists(meta_f):
        m = json.load(open(meta_f))
        if m.get("url") == r["url"] and os.path.isdir(os.path.join(a.dest, m.get("db_dir", "\0"))):
            log(f"already provisioned: {a.dest}/{m['db_dir']} ({m['species']} {m['version']} {m['flavour']})")
            return 0
    log(f"{r['species']} {r['version']} ({r['flavour']}, {r['n_isolates']} isolates): {url}")
    size, last_mod = http_head(r["url"])
    if r.get("size_bytes") and size and int(r["size_bytes"]) != size:
        log(f"note: server size {size} differs from catalogue {r['size_bytes']} (database re-published?)")
    free = shutil.disk_usage(a.dest).free
    if size and free < 2.5 * size:
        log(f"WARNING: {free / 1e9:.1f} GB free in {a.dest}; archive + unpacked database need ~{2.5 * size / 1e9:.1f} GB")
    archive = os.path.join(a.dest, os.path.basename(r["url"]))
    got = download(url, archive, a.threads, size)
    if size and got != size:
        raise SystemExit(f"[provision_poppunk_db] incomplete download: {got} of {size} bytes")
    tmp = os.path.join(a.dest, ".unpack")
    shutil.rmtree(tmp, ignore_errors=True)
    extract(archive, tmp, a.threads)
    src, prefix = find_db_dir(tmp)
    final = os.path.join(a.dest, prefix)
    shutil.rmtree(final, ignore_errors=True)
    if os.path.abspath(src) == os.path.abspath(tmp):
        os.rename(tmp, final)
    else:
        shutil.move(src, final)
        shutil.rmtree(tmp, ignore_errors=True)
    ext_out = os.path.join(a.dest, "external_clusters.csv")
    open(ext_out, "w").close()
    if r.get("external_clusters_url"):
        download(r["external_clusters_url"], ext_out + ".part", 1, http_head(r["external_clusters_url"])[0])
        os.replace(ext_out + ".part", ext_out)
    if not a.keep_archive:
        os.remove(archive)
    files = sorted(os.listdir(final))
    meta = dict(species=r["species"], species_key=r["species_key"], version=r["version"], flavour=r["flavour"],
                n_isolates=r["n_isolates"], url=r["url"], download_url=url, size_bytes=got, last_modified=last_mod,
                external_clusters_url=r.get("external_clusters_url", ""),
                external_clusters_note=r.get("external_clusters_note", ""), db_dir=prefix, files=files,
                provisioned=dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"))
    if f"{prefix}.h5" not in files:
        log(f"WARNING: {prefix}/{prefix}.h5 not found (files: {', '.join(files[:8])}); poppunk_assign may reject it")
    json.dump(meta, open(meta_f, "w"), indent=2)
    log(f"done: {final} ({len(files)} files)" + (f"; external clusters: {ext_out}" if os.path.getsize(ext_out) else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
