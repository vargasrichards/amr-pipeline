#!/usr/bin/env python3
"""Provision a pinned, offline copy of the AMRrules interpretation engine and its resources.

AMRrules (ESGEM-AMR Working Group, https://github.com/AMRverse/AMRrules, GPL-3.0) interprets AMRFinderPlus
calls with organism-specific expert rules and maps AMRFinderPlus Subclass to CARD drugs/classes. Its own
`amrrules --download-resources` fetches the *latest* NCBI files into the installed package; this script instead
pins every input so a run is reproducible:

  * AMRrules source      github.com/AMRverse/AMRrules/archive/refs/tags/<--amrrules-version>.tar.gz
                         (rules/*.tsv are cleaned and keyed exactly as the upstream copy_rules.py does)
  * RefGene hierarchy    ftp.ncbi.nlm.nih.gov/.../AMRFinderPlus/database/<format>/<db version>/ReferenceGeneHierarchy.txt
                         for the AMRFinderPlus database version actually used (read from --amrfinder-db)
  * CARD ontology        card.mcmaster.ca ontology-v<--card-version>.tar.bz2 (aro.obo, ncbi_taxonomy.tsv)
  * CARD categories      card.mcmaster.ca broadstreet-v<--card-version>.tar.bz2 (aro_categories.tsv)
                         (AMRrules v1.0.1 itself downloads CARD 4.0.1; keep --card-version at that value)

Output (--dest): amrrules/ (importable package with rules/ and resources/ filled) and provenance.tsv
(item, version, url, sha256). Standard library only.

Usage: provision_amrrules.py --amrfinder-db DIR --dest DIR [--amrrules-version v1.0.1] [--card-version 4.0.1]
"""
import argparse
import csv
import hashlib
import io
import os
import shutil
import sys
import tarfile
import tempfile
import urllib.request

AMRRULES_URL = "https://github.com/AMRverse/AMRrules/archive/refs/tags/{v}.tar.gz"
NCBI_DB_URL = "https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/{fmt}/{ver}/"
CARD_ONTOLOGY_URL = "https://card.mcmaster.ca/download/5/ontology-v{v}.tar.bz2"
CARD_DATA_URL = "https://card.mcmaster.ca/download/0/broadstreet-v{v}.tar.bz2"
UA = {"User-Agent": "bacterial-amr-genomes/provision_amrrules (+https://github.com/vargasrichards/amr-pipeline)"}


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--amrfinder-db", required=True, help="AMRFinderPlus database dir (DIR or DIR/latest)")
    p.add_argument("--amrfinder-db-version", help="override the database version (default: <db>/version.txt)")
    p.add_argument("--amrrules-version", default="v1.0.1")
    p.add_argument("--card-version", default="4.0.1", help="CARD ontology/data version used by AMRrules")
    p.add_argument("--dest", required=True)
    return p.parse_args(argv)


def fetch(url, tries=3):
    """Download a URL into memory (bytes), retrying transient failures."""
    last = None
    for _ in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=300) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001 - report the last error
            last = e
    sys.exit(f"[provision_amrrules] download failed: {url}: {last}")


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def db_versions(db, override=None):
    """(database version, FTP format directory) of an AMRFinderPlus database directory."""
    d = os.path.join(db, "latest") if os.path.isdir(os.path.join(db, "latest")) else db
    ver = override or open(os.path.join(d, "version.txt")).read().strip()
    fmt_file = os.path.join(d, "database_format_version.txt")
    fmt = open(fmt_file).read().strip() if os.path.exists(fmt_file) else "4.0.0"
    return ver, ".".join(fmt.split(".")[:2])


def clean_rules(src_rules, dst_rules):
    """Replicates upstream copy_rules.py: drop empty rows and the spec's required/optional row, strip cells,
    then write rule_key_file.tsv (organism -> rules file stem)."""
    os.makedirs(dst_rules, exist_ok=True)
    key = {}
    for fn in sorted(os.listdir(src_rules)):
        if not fn.endswith(".tsv") or fn == "rule_key_file.tsv":
            continue
        rows = []
        with open(os.path.join(src_rules, fn), newline="") as fh:
            for row in csv.reader(fh, delimiter="\t"):
                if not row or all(c.strip() == "" for c in row):
                    continue
                if len(row) > 1 and row[0].lower() in ("required", "optional"):
                    continue
                rows.append([c.strip() for c in row])
        with open(os.path.join(dst_rules, fn), "w", newline="") as fh:
            csv.writer(fh, delimiter="\t").writerows(rows)
        ix = rows[0].index("organism") if rows and "organism" in rows[0] else None
        for r in rows[1:]:
            if ix is not None and ix < len(r):
                key[r[ix]] = os.path.splitext(fn)[0]
    with open(os.path.join(dst_rules, "rule_key_file.tsv"), "w", newline="") as fh:
        csv.writer(fh, delimiter="\t").writerows(sorted(key.items()))
    return key


def extract_members(data, names, dest):
    """Extract the named members (basename match) of a tar archive held in memory into dest."""
    found = set()
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:*") as tf:
        for m in tf.getmembers():
            b = os.path.basename(m.name)
            if m.isfile() and b in names:
                with tf.extractfile(m) as src, open(os.path.join(dest, b), "wb") as out:
                    shutil.copyfileobj(src, out)
                found.add(b)
    missing = set(names) - found
    if missing:
        sys.exit(f"[provision_amrrules] archive lacks {sorted(missing)}")


def main(argv=None):
    a = parse_args(argv)
    prov = []
    os.makedirs(a.dest, exist_ok=True)
    pkg = os.path.join(a.dest, "amrrules")
    if os.path.exists(pkg):
        shutil.rmtree(pkg)

    url = AMRRULES_URL.format(v=a.amrrules_version)
    data = fetch(url)
    prov.append(("AMRrules source", a.amrrules_version, url, sha256(data)))
    with tempfile.TemporaryDirectory() as tmp:
        with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tf:
            tf.extractall(tmp, filter="data") if sys.version_info >= (3, 12) else tf.extractall(tmp)
        root = os.path.join(tmp, os.listdir(tmp)[0])
        shutil.copytree(os.path.join(root, "src", "amrrules"), pkg)
        key = clean_rules(os.path.join(root, "rules"), os.path.join(pkg, "rules"))
        shutil.copy(os.path.join(root, "LICENSE"), os.path.join(a.dest, "AMRrules_LICENSE"))
    res = os.path.join(pkg, "resources")
    os.makedirs(res, exist_ok=True)

    ver, fmt = db_versions(a.amrfinder_db, a.amrfinder_db_version)
    url = NCBI_DB_URL.format(fmt=fmt, ver=ver) + "ReferenceGeneHierarchy.txt"
    data = fetch(url)
    open(os.path.join(res, "ReferenceGeneHierarchy.txt"), "wb").write(data)
    prov.append(("AMRFinderPlus ReferenceGeneHierarchy.txt", ver, url, sha256(data)))
    with open(os.path.join(res, "version.txt"), "w") as fh:
        fh.write(ver + "\n")

    url = CARD_ONTOLOGY_URL.format(v=a.card_version)
    data = fetch(url)
    extract_members(data, {"aro.obo", "ncbi_taxonomy.tsv"}, res)
    prov.append(("CARD ontology (aro.obo, ncbi_taxonomy.tsv)", a.card_version, url, sha256(data)))
    url = CARD_DATA_URL.format(v=a.card_version)
    data = fetch(url)
    extract_members(data, {"aro_categories.tsv"}, res)
    prov.append(("CARD data (aro_categories.tsv)", a.card_version, url, sha256(data)))

    with open(os.path.join(a.dest, "provenance.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["item", "version", "url", "sha256"])
        w.writerows(prov)
    print(f"[provision_amrrules] AMRrules {a.amrrules_version}: {len(key)} organisms with rules; "
          f"AMRFinderPlus db {ver}; CARD {a.card_version} -> {a.dest}", file=sys.stderr)


if __name__ == "__main__":
    main()
