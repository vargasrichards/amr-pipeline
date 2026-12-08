#!/usr/bin/env python3
"""
fetch_reference.py - download one NCBI assembly as a gzipped FASTA (for params.skani_reference).

Uses the NCBI Datasets v2 genome download endpoint (GENOME_FASTA only) and writes <out> (.fna.gz) atomically.
Standard library only; set NCBI_API_KEY to raise NCBI's rate limit.

Usage: python3 bin/fetch_reference.py GCF_026167765.1 ~/db/reference/GCF_026167765.1.fna.gz
"""
import gzip, io, os, shutil, sys, tempfile, urllib.request, zipfile

API = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{acc}/download?include_annotation_type=GENOME_FASTA"


def main():
    if len(sys.argv) != 3 or not sys.argv[1].startswith(("GCF_", "GCA_")):
        sys.exit(__doc__)
    acc, out = sys.argv[1], os.path.expanduser(sys.argv[2])
    req = urllib.request.Request(API.format(acc=acc))
    if os.environ.get("NCBI_API_KEY"):
        req.add_header("api-key", os.environ["NCBI_API_KEY"])
    with urllib.request.urlopen(req, timeout=600) as r:
        data = r.read()
    z = zipfile.ZipFile(io.BytesIO(data))
    fna = [n for n in z.namelist() if n.endswith((".fna", ".fa", ".fasta")) and f"/{acc}/" in n]
    if len(fna) != 1:
        sys.exit(f"[fetch_reference] expected one FASTA for {acc} in the NCBI package, found {fna}")
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=os.path.dirname(os.path.abspath(out)), suffix=".tmp")
    with os.fdopen(fd, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb") as gz, z.open(fna[0]) as src:
        shutil.copyfileobj(src, gz)
    os.chmod(tmp, 0o644)
    os.replace(tmp, out)
    n = sum(1 for line in gzip.open(out, "rt") if line.startswith(">"))
    print(f"[fetch_reference] {acc}: {n} sequence(s) -> {out}")


if __name__ == "__main__":
    main()
