#!/usr/bin/env python3
"""Provision a pinned copy of the CDC pneumococcal PBP -> beta-lactam MIC predictor.

Source: GlobalPneumoSeq/spn-pbp-amr (the standalone predictor used by the GPS Pipeline; a fork of Pathogenwatch's
spn-resistance-pbp, itself a modified version of Ben Metcalf's CDC Spn_Scripts_Reference). Method: Li et al. 2016
(mBio 7:e00756-16) and Li et al. 2017 (BMC Genomics 18:621). The predictor code, reference PBP database and
random-forest models are used unchanged; this script only downloads the pinned tag, records its sha256, makes the
scripts executable (BLAST databases are built per task by run_spn_pbp.sh).

Output (--dest): the predictor tree (spn_pbp_amr, pw_wrapper.sh, bLactam_MIC_Rscripts/, SPN_Reference_DB/ ...)
plus provenance.tsv (item, version, url, sha256). Standard library only.

Usage: provision_spn_pbp.py --version 20260916 --dest DIR
"""
import argparse
import hashlib
import io
import os
import shutil
import stat
import sys
import tarfile
import tempfile
import urllib.request

URL = "https://github.com/GlobalPneumoSeq/spn-pbp-amr/archive/refs/tags/{v}.tar.gz"
UA = {"User-Agent": "bacterial-amr-genomes/provision_spn_pbp (+https://github.com/vargasrichards/amr-pipeline)"}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--version", default="20260916", help="spn-pbp-amr release tag")
    p.add_argument("--dest", required=True)
    a = p.parse_args(argv)

    url = URL.format(v=a.version)
    data = None
    for _ in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=600) as r:
                data = r.read()
            break
        except Exception as e:  # noqa: BLE001
            err = e
    if data is None:
        sys.exit(f"[provision_spn_pbp] download failed: {url}: {err}")
    digest = hashlib.sha256(data).hexdigest()

    if os.path.exists(a.dest):
        shutil.rmtree(a.dest)
    with tempfile.TemporaryDirectory() as tmp:
        with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tf:
            tf.extractall(tmp, filter="data") if sys.version_info >= (3, 12) else tf.extractall(tmp)
        root = os.path.join(tmp, os.listdir(tmp)[0])
        shutil.copytree(root, a.dest)

    for dp, _dn, fns in os.walk(a.dest):
        for fn in fns:
            if fn.endswith((".sh", ".pl")) or fn == "spn_pbp_amr":
                f = os.path.join(dp, fn)
                os.chmod(f, os.stat(f).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    with open(os.path.join(a.dest, "provenance.tsv"), "w") as fh:
        fh.write("item\tversion\turl\tsha256\n")
        fh.write(f"spn-pbp-amr (CDC PBP beta-lactam MIC predictor)\t{a.version}\t{url}\t{digest}\n")
    print(f"[provision_spn_pbp] spn-pbp-amr {a.version} (sha256 {digest[:12]}...) -> {a.dest}", file=sys.stderr)


if __name__ == "__main__":
    main()
