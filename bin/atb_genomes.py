#!/usr/bin/env python3
"""
atb_genomes.py - AllTheBacteria (ATB) as an extra genome source, through atb-cli (stdlib only, Python >= 3.8).

AllTheBacteria re-assembles every public Illumina bacterial read set with one pipeline (Shovill) and publishes the
assemblies with CheckM2, assembly statistics, sylph species calls (GTDB), MLST and a high-quality flag (hq_filter).
atb-cli (https://allthebacteria.github.io/atb-cli/) queries that metadata from a local index; this script turns its
output into the pipeline's own tables.  ATB assemblies are short-read drafts (contig level), so they are only
selected when params.assembly_levels includes contig (docs/CONTRACT.md "AllTheBacteria").

Sub-commands
  normalise  atb query TSV -> atb_genomes.tsv (fixed columns, GTDB species suffixes removed, GC in %)
  stub       synthetic atb_genomes.tsv for `nextflow -stub` (no atb, no network)
  download   selected_atb.tsv (sample, url) -> STORE/genomes/<sample>.fna.gz (resumable; existing valid files are
             kept) + atb_manifest.tsv (fetch/genome_manifest.tsv columns) + atb_metadata.tsv (metadata.tsv columns:
             species, collection_year, country, mlst from ATB) + atb_download_summary.txt

ATB_COLUMNS is what ATB_QUERY asks `atb query --columns` for (docs/reference/columns.md of atb-cli).
"""
import argparse, concurrent.futures, csv, gzip, os, re, shutil, sys, time, urllib.error, urllib.request

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))

ATB_COLUMNS = ["sample_accession", "run_accession", "assembly_accession", "sylph_species", "scientific_name",
               "hq_filter", "dataset", "aws_url", "total_length", "number", "N50", "Completeness_General",
               "Contamination", "GC_Content", "mlst_scheme", "mlst_st", "country", "collection_date"]
OUT_COLS = ["sample", "run_accession", "assembly_accession", "species", "sylph_species", "scientific_name",
            "hq_filter", "dataset", "url", "genome_length", "n_contigs", "contig_n50", "checkm_completeness",
            "checkm_contamination", "gc_percent", "mlst_scheme", "mlst_st", "country", "collection_date"]
MANIFEST_COLS = ["requested", "status", "resolved", "resolution", "organism", "assembly_level", "source", "fna_path",
                 "download_error"]
MISSING = {"", "na", "nan", "none", "null", "-", "unknown"}
UA = "amr-pipeline atb_genomes.py (AllTheBacteria assembly download)"


def clean(v):
    v = (v or "").strip()
    return "" if v.lower() in MISSING else v


def gtdb_species(name):
    """GTDB name -> NCBI-style binomial: alphabetic clade suffixes removed ('Enterococcus_B faecium' ->
    'Enterococcus faecium', 'Campylobacter_D jejuni_A' -> 'Campylobacter jejuni')."""
    t = clean(name).split()
    return " ".join(re.sub(r"_[A-Z]+$", "", x) for x in t[:2])


def gc_percent(v):
    """CheckM2 GC_Content is a fraction (0.397); percent with 2 decimals, '' if unknown."""
    try:
        x = float(v)
    except (TypeError, ValueError):
        return ""
    return f"{x * 100 if x <= 1 else x:.2f}"


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, cols, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})


def normalise_rows(rows):
    """atb query rows -> OUT_COLS rows (one per sample; first row wins)."""
    out, seen = [], set()
    for r in rows:
        s = clean(r.get("sample_accession"))
        if not s or s in seen:
            continue
        seen.add(s)
        out.append({
            "sample": s, "run_accession": clean(r.get("run_accession")),
            "assembly_accession": clean(r.get("assembly_accession")),
            "species": gtdb_species(r.get("sylph_species")), "sylph_species": clean(r.get("sylph_species")),
            "scientific_name": clean(r.get("scientific_name")), "hq_filter": clean(r.get("hq_filter")),
            "dataset": clean(r.get("dataset")), "url": clean(r.get("aws_url")),
            "genome_length": clean(r.get("total_length")), "n_contigs": clean(r.get("number")),
            "contig_n50": clean(r.get("N50")), "checkm_completeness": clean(r.get("Completeness_General")),
            "checkm_contamination": clean(r.get("Contamination")), "gc_percent": gc_percent(r.get("GC_Content")),
            "mlst_scheme": clean(r.get("mlst_scheme")), "mlst_st": clean(r.get("mlst_st")),
            "country": clean(r.get("country")), "collection_date": clean(r.get("collection_date")),
        })
    return sorted(out, key=lambda r: r["sample"])


def stub_rows(species="Streptococcus pneumoniae"):
    """Synthetic ATB records: one isolate also in the NCBI stub (BioSample SAMN9900000001, deduplicated in favour
    of NCBI), two ATB-only HQ drafts and one below the CheckM thresholds."""
    base = "https://allthebacteria-assemblies.s3.eu-west-2.amazonaws.com/"
    def r(s, comp, cont, n50, ctg, hq="PASS", year="2019", country="Malawi", st="217"):
        return dict(sample_accession=s, run_accession="ERR" + s[-7:], assembly_accession="NA",
                    sylph_species=species, scientific_name=species, hq_filter=hq, dataset="2024-08",
                    aws_url=base + s + ".fa.gz", total_length="2090000", number=str(ctg), N50=str(n50),
                    Completeness_General=comp, Contamination=cont, GC_Content="0.397", mlst_scheme="spneumoniae",
                    mlst_st=st, country=country, collection_date=year)
    return [r("SAMN9900000001", "99.9", "0.2", 90000, 45),
            r("SAMEA90000001", "99.6", "0.3", 120000, 35, year="2004-05", st="615"),
            r("SAMEA90000002", "99.2", "0.8", 70000, 60, country="Nepal", year="2016"),
            r("SAMEA90000003", "84.0", "6.1", 9000, 700, hq="FAIL")]


# ------------------------------------------------------------------------------------------------ download
def valid_gzip(path):
    """True when `path` is a complete gzip file (reads it through)."""
    try:
        with gzip.open(path, "rb") as fh:
            while fh.read(1 << 20):
                pass
        return os.path.getsize(path) > 0
    except (OSError, EOFError):
        return False


def fetch(url, dest, retries=5, timeout=300):
    """Download url -> dest (via dest.part, resumed with Range when the server allows); '' or the last error."""
    part = dest + ".part"
    err = ""
    for attempt in range(1, retries + 1):
        try:
            have = os.path.getsize(part) if os.path.exists(part) else 0
            req = urllib.request.Request(url, headers={"User-Agent": UA, **({"Range": f"bytes={have}-"} if have else {})})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                mode = "ab" if have and resp.status == 206 else "wb"
                with open(part, mode) as out:
                    shutil.copyfileobj(resp, out, 1 << 20)
            if not valid_gzip(part):
                os.remove(part)
                raise OSError("not a complete gzip file")
            os.replace(part, dest)
            return ""
        except urllib.error.HTTPError as e:
            err = f"HTTP {e.code}"
            if e.code == 416 and os.path.exists(part):
                os.remove(part)
            elif 400 <= e.code < 500 and e.code != 429:
                return err
        except (urllib.error.URLError, OSError, TimeoutError) as e:
            err = str(getattr(e, "reason", e))[:200]
        time.sleep(min(60, 2 ** attempt))
    return err or "download failed"


def stub_genome(dest, sample):
    with gzip.open(dest, "wt") as fh:
        fh.write(f">{sample}_contig1\nACGTACGTACGT\n")


def download(a):
    table = {r["sample"]: r for r in read_tsv(a.table)} if a.table else {}
    sel = [r for r in read_tsv(a.selected) if r.get("sample")]
    gdir = os.path.join(a.store, "genomes")
    os.makedirs(gdir, exist_ok=True)

    def one(r):
        s, url = r["sample"], r.get("url") or table.get(s, {}).get("url", "")
        dest = os.path.join(gdir, s + ".fna.gz")
        if os.path.exists(dest) and (a.stub or valid_gzip(dest)):
            return s, dest, "", "present"
        if a.stub:
            stub_genome(dest, s)
            return s, dest, "", "downloaded"
        if not url:
            return s, "", "no assembly URL", "failed"
        e = fetch(url, dest)
        return (s, dest, "", "downloaded") if not e else (s, "", e, "failed")

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, a.threads)) as ex:
        res = sorted(ex.map(one, sel))
    man, meta = [], []
    for s, path, err, how in res:
        t = table.get(s, {})
        man.append({"requested": s, "status": "ok", "resolved": s, "resolution": "atb",
                    "organism": t.get("sylph_species", ""), "assembly_level": "Contig",
                    "source": "atb" if not err else "failed", "fna_path": os.path.abspath(path) if path else "",
                    "download_error": err})
        mlst = f"MLST.{t['mlst_scheme']}.{t['mlst_st']}" if t.get("mlst_scheme") and t.get("mlst_st") else ""
        meta.append({"requested": s, "status": "ok", "resolved": s, "resolution": "atb",
                     "species": t.get("species", ""), "collection_year": parse_year(t.get("collection_date", "")),
                     "country": t.get("country", ""), "mlst": mlst, "metadata_sources": "atb"})
    write_tsv(os.path.join(a.outdir, "atb_manifest.tsv"), MANIFEST_COLS, man)
    meta_cols = a.metadata_cols.split(",") if a.metadata_cols else list(meta[0].keys()) if meta else ["requested"]
    write_tsv(os.path.join(a.outdir, "atb_metadata.tsv"), meta_cols, meta)
    n = {k: sum(1 for x in res if x[3] == k) for k in ("present", "downloaded", "failed")}
    with open(os.path.join(a.outdir, "atb_download_summary.txt"), "w") as fh:
        fh.write(f"selected\t{len(sel)}\n" + "".join(f"{k}\t{v}\n" for k, v in n.items()))
        for s, _p, err, how in res:
            if how == "failed":
                fh.write(f"failed\t{s}\t{err}\n")
    print(f"[atb] {len(sel)} selected: {n}", file=sys.stderr)
    if n["failed"] and a.fail_on_error:
        sys.exit(f"[atb] {n['failed']} downloads failed")


def parse_year(txt):
    """Year of an ENA collection date when unambiguous (YYYY, YYYY-MM, YYYY-MM-DD); else ''."""
    m = re.match(r"^(\d{4})(?:-\d{1,2}(?:-\d{1,2})?)?$", (txt or "").strip())
    return m.group(1) if m else ""


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    n = sub.add_parser("normalise", help="atb query TSV -> atb_genomes.tsv")
    n.add_argument("query_tsv")
    n.add_argument("out")
    s = sub.add_parser("stub", help="synthetic atb_genomes.tsv")
    s.add_argument("out")
    s.add_argument("--species", default="Streptococcus pneumoniae")
    d = sub.add_parser("download", help="selected ATB assemblies -> genome store")
    d.add_argument("--selected", required=True, help="selected_atb.tsv from discover (sample, url)")
    d.add_argument("--table", help="atb_genomes.tsv (organism, MLST, country, collection date)")
    d.add_argument("--store", required=True, help="genome store; files go to STORE/genomes/<sample>.fna.gz")
    d.add_argument("--threads", type=int, default=4)
    d.add_argument("--metadata-cols", default="", help="comma list: header of metadata.tsv (fetch_genomes META_COLS)")
    d.add_argument("--fail-on-error", action="store_true")
    d.add_argument("--stub", action="store_true", help="write tiny synthetic genomes instead of downloading")
    d.add_argument("--outdir", default=".")
    a = p.parse_args(argv)
    if a.cmd == "normalise":
        rows = normalise_rows(read_tsv(a.query_tsv))
        write_tsv(a.out, OUT_COLS, rows)
        print(f"[atb] {len(rows)} ATB assemblies", file=sys.stderr)
    elif a.cmd == "stub":
        write_tsv(a.out, OUT_COLS, normalise_rows(stub_rows(a.species)))
    else:
        if not a.metadata_cols:
            import fetch_genomes as fg
            a.metadata_cols = ",".join(fg.META_COLS)
        download(a)


if __name__ == "__main__":
    main()
