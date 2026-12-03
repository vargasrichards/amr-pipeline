#!/usr/bin/env python3
"""
fetch_genomes.py - reproducible, resumable download of NCBI assemblies (GCA_/GCF_)
from a plain-text accession list, with handling of retired / superseded entries.

Stdlib only (Python >= 3.8). Talks to the NCBI Datasets v2 REST API.

Sub-commands (run in this order; each is idempotent and safe to re-run):
  resolve   accessions.txt -> OUT/resolution.tsv   (current / replaced / suppressed / not_found / invalid)
  download  OUT/resolution.tsv -> OUT/genomes/<requested_acc>.fna.gz [+ .gff.gz ...]  (shardable for Slurm arrays)
  merge     per-shard status files -> OUT/manifest.tsv + OUT/summary.txt
  metadata  accessions / OUT/resolution.tsv -> OUT/metadata.tsv  (NCBI Datasets + BV-BRC; optional BV-BRC AMR phenotypes:
            --sources ...,bvbrc_amr also writes bvbrc_amr_phenotypes.tsv and phenotypes_collapsed.tsv
            = sample, antibiotic, phenotype, n_records; laboratory-method rows only, 'conflict' when calls disagree)

Optional: export NCBI_API_KEY=... (raises rate limit from 5 to 10 requests/s).
The key is only ever sent to api.ncbi.nlm.nih.gov, never to BV-BRC.
"""
import argparse, csv, datetime as dt, gzip, hashlib, http.client, io, json, os, random, re, shutil
import sys, threading, time, urllib.error, urllib.parse, urllib.request, zipfile
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed

API = "https://api.ncbi.nlm.nih.gov/datasets/v2"
ACC_RE = re.compile(r"^(GC[AF])_(\d{9})(?:\.(\d+))?$")
INCLUDE_MAP = {  # CLI-style name -> (API annotation type, filename suffix in output)
    "genome": ("GENOME_FASTA", ".fna.gz"),
    "gff3": ("GENOME_GFF", ".gff.gz"),
    "gbff": ("GENOME_GBFF", ".gbff.gz"),
    "gtf": ("GENOME_GTF", ".gtf.gz"),
    "cds": ("CDS_FASTA", ".cds.fna.gz"),
    "rna": ("RNA_FASTA", ".rna.fna.gz"),
    "protein": ("PROT_FASTA", ".faa.gz"),
}
RES_COLS = ["requested", "status", "resolved", "resolution", "note", "paired_accession",
            "assembly_name", "organism", "assembly_level", "release_date", "revision_identical_flag"]

# ---------------------------------------------------------------- HTTP layer
class RateLimiter:
    """Thread-safe minimum spacing between requests (per process)."""
    def __init__(self, rps):
        self.gap, self.lock, self.next = 1.0 / rps, threading.Lock(), 0.0
    def wait(self):
        with self.lock:
            now = time.monotonic()
            t = max(now, self.next)
            self.next = t + self.gap
        if t > now:
            time.sleep(t - now)

LIMITER = RateLimiter(3.0)
UA = "ncbi-fetch-genomes/1.0 (reproducible assembly download script)"

def http_get(url, retries=6, timeout=180, binary=False):
    """GET with exponential backoff + jitter; honours Retry-After; returns (status, body).
    4xx other than 429 are returned (not retried); persistent 5xx/network errors raise."""
    headers = {"User-Agent": UA, "Accept": "application/json"}
    if os.environ.get("NCBI_API_KEY"):
        headers["api-key"] = os.environ["NCBI_API_KEY"]
    last = None
    for attempt in range(retries):
        LIMITER.wait()
        try:
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                body = r.read()
                return r.status, (body if binary else json.loads(body or b"{}"))
        except urllib.error.HTTPError as e:
            body = e.read()
            if e.code == 429 or e.code >= 500:
                ra = e.headers.get("Retry-After")
                delay = float(ra) if ra and ra.isdigit() else min(2 ** attempt * 2, 120)
                last = f"HTTP {e.code}"
            else:
                try:
                    return e.code, (body if binary else json.loads(body or b"{}"))
                except Exception:
                    return e.code, body
        except (urllib.error.URLError, http.client.HTTPException, TimeoutError, ConnectionError, OSError, json.JSONDecodeError) as e:
            delay, last = min(2 ** attempt * 2, 120), repr(e)
        time.sleep(delay + random.uniform(0, 1.5))
    raise RuntimeError(f"giving up on {url[:120]} after {retries} attempts: {last}")

# ---------------------------------------------------------------- helpers
def read_accessions(path):
    """Normalise (strip, upper-case, drop comments/blank, take first column), de-duplicate keeping order."""
    seen, out = set(), []
    for line in open(path, encoding="utf-8-sig"):
        line = line.split("#")[0].strip()
        if not line:
            continue
        a = re.split(r"[\s,;\t]+", line)[0].strip().upper()
        if a not in seen:
            seen.add(a); out.append(a)
    return out

def chunks(xs, n):
    for i in range(0, len(xs), n):
        yield xs[i:i + n]

def fetch_reports(accs):
    """accession -> dataset_report dict for those NCBI knows as live records. Missing accession => absent."""
    out = {}
    batches = list(chunks(sorted(set(accs)), 50))
    for n, batch in enumerate(batches, 1):
        if n % 20 == 0:
            print(f"[resolve] dataset_report batch {n}/{len(batches)}", file=sys.stderr, flush=True)
        token = None
        while True:      # the API pages at 20 reports by default: follow next_page_token or later accessions are silently dropped
            url = f"{API}/genome/accession/{','.join(batch)}/dataset_report?page_size=1000"
            if token:
                url += "&page_token=" + urllib.parse.quote(token)
            st, j = http_get(url)
            if st != 200:
                raise RuntimeError(f"dataset_report HTTP {st}: {str(j)[:200]}")
            for r in j.get("reports", []):
                out[r["accession"]] = r
            token = j.get("next_page_token")
            if not token:
                break
    return out

def revisions(acc):
    st, j = http_get(f"{API}/genome/accession/{acc}/revision_history")
    return j.get("assembly_revisions", []) if st == 200 and isinstance(j, dict) else []

def meta(rep):
    ai = rep.get("assembly_info", {})
    return dict(paired_accession=rep.get("paired_accession", ""),
                assembly_name=ai.get("assembly_name", ""),
                organism=rep.get("organism", {}).get("organism_name", ""),
                assembly_level=ai.get("assembly_level", ""),
                release_date=ai.get("release_date", ""))

def is_live(rep):
    return rep is not None and rep.get("assembly_info", {}).get("assembly_status", "current") == "current"

# ---------------------------------------------------------------- resolve
def classify(requested, reports, rev_lookup, allow_replace=True):
    """Pure function (unit-testable). Returns a row dict for resolution.tsv."""
    row = {c: "" for c in RES_COLS}
    row["requested"] = requested
    m = ACC_RE.match(requested)
    if not m:
        row.update(status="invalid", note="not a GCA_/GCF_ accession")
        return row
    if not m.group(3):
        row.update(status="invalid", note="no version suffix (e.g. .1); BV-BRC accessions are normally versioned")
        return row
    rep = reports.get(requested)
    if rep is not None:
        row.update(meta(rep))
        astat = rep.get("assembly_info", {}).get("assembly_status", "current")
        if astat == "current":
            row.update(status="ok", resolved=requested, resolution="exact")
            return row
        row["note"] = f"NCBI assembly_status={astat}; "  # suppressed / replaced etc: look for a live successor below
    if not allow_replace:
        row.update(status="retired", note=row["note"] + "not live at NCBI; replacement lookup disabled")
        return row
    # retired / superseded / suppressed: walk revision history, newest first, prefer same database
    prefix = m.group(1)
    same, other = [], []
    for r in rev_lookup(requested):
        flag = r.get("identical")
        for key, bucket in (("genbank_accession", "GCA"), ("refseq_accession", "GCF")):
            cand = r.get(key)
            if cand and cand != requested:
                (same if bucket == prefix else other).append((cand, flag))
    for cand, flag in same + other:
        crep = reports.get(cand)
        if is_live(crep):
            kind = "newer_version_same_db" if cand[:3] == prefix else "other_database_counterpart"
            row.update(meta(crep))
            row.update(status="replaced", resolved=cand, resolution=kind, revision_identical_flag=str(flag),
                       note=row["note"] + f"{requested} retired; using {cand}")
            return row
    row.update(status="not_found" if not row["note"] else "retired",
               note=row["note"] + "no live record or live successor at NCBI (retired/withdrawn/typo)")
    return row

def cmd_resolve(a):
    accs = read_accessions(a.accessions)
    os.makedirs(a.outdir, exist_ok=True)
    print(f"[resolve] {len(accs)} unique accessions", file=sys.stderr)
    valid = [x for x in accs if ACC_RE.match(x) and ACC_RE.match(x).group(3)]
    reports = fetch_reports(valid)
    # second pass: candidate replacements for anything not live
    cache = {}
    def rev_lookup(acc):
        if acc not in cache:
            cache[acc] = revisions(acc)
            if len(cache) % 50 == 0:
                print(f"[resolve] revision lookups done: {len(cache)}", file=sys.stderr, flush=True)
        return cache[acc]
    need = [x for x in valid if not is_live(reports.get(x))]
    print(f"[resolve] {len(valid) - len(need)} live, {len(need)} need replacement lookup", file=sys.stderr, flush=True)
    cands = set()
    if a.replacement != "none":
        for x in need:
            for r in rev_lookup(x):
                cands.update(v for v in (r.get("genbank_accession"), r.get("refseq_accession")) if v)
        cands -= set(reports)
        reports.update(fetch_reports(sorted(cands)))
    rows = [classify(x, reports, rev_lookup, allow_replace=(a.replacement != "none")) for x in accs]
    tmp = os.path.join(a.outdir, "resolution.tsv.tmp")
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, RES_COLS, delimiter="\t"); w.writeheader(); w.writerows(rows)
    os.replace(tmp, os.path.join(a.outdir, "resolution.tsv"))
    prov = dict(date_utc=dt.datetime.utcnow().isoformat() + "Z", api=API, input=os.path.abspath(a.accessions),
                input_sha256=hashlib.sha256(open(a.accessions, "rb").read()).hexdigest(),
                replacement_policy=a.replacement, script_sha256=hashlib.sha256(open(__file__, "rb").read()).hexdigest())
    json.dump(prov, open(os.path.join(a.outdir, "provenance.json"), "w"), indent=2)
    from collections import Counter
    c = Counter((r["status"], r["resolution"]) for r in rows)
    for k, v in sorted(c.items()):
        print(f"[resolve] {k[0]:10s} {k[1]:28s} {v}", file=sys.stderr)

# ---------------------------------------------------------------- download
def md5_of(fp, bufsize=1 << 20):
    h = hashlib.md5()
    for b in iter(lambda: fp.read(bufsize), b""):
        h.update(b)
    return h.hexdigest()

def download_one(resolved, include, outdir):
    """Fetch zip for one accession, verify, write gz outputs atomically. Returns dict of output paths + sha256."""
    types = "&".join(f"include_annotation_type={INCLUDE_MAP[i][0]}" for i in include)
    st, data = http_get(f"{API}/genome/accession/{resolved}/download?{types}&hydrated=FULLY_HYDRATED",
                        binary=True, timeout=600)
    if st != 200:
        raise RuntimeError(f"download HTTP {st}: {data[:200]!r}")
    z = zipfile.ZipFile(io.BytesIO(data))
    bad = z.testzip()
    if bad:
        raise RuntimeError(f"corrupt zip member {bad}")
    md5s = {}
    for line in z.read("md5sum.txt").decode().splitlines():
        h, _, p = line.partition("  "); md5s[p.strip()] = h
    outs = {}
    for inc in include:
        suffix = INCLUDE_MAP[inc][1]
        pats = {"genome": lambda n: n.endswith("_genomic.fna"), "gff3": lambda n: n.endswith("genomic.gff"),
                "gbff": lambda n: n.endswith("genomic.gbff"), "gtf": lambda n: n.endswith("genomic.gtf"),
                "cds": lambda n: n.endswith("cds_from_genomic.fna"), "rna": lambda n: n.endswith("rna.fna"),
                "protein": lambda n: n.endswith("protein.faa")}[inc]
        members = [n for n in z.namelist() if f"/{resolved}/" in n and pats(n)]
        if not members:
            if inc == "genome":
                raise RuntimeError("no genomic FASTA in zip")
            outs[inc] = None            # e.g. GFF absent for GenBank-only assemblies: not an error
            continue
        member = members[0]
        with z.open(member) as fh:
            raw = fh.read()
        if hashlib.md5(raw).hexdigest() != md5s.get(member):
            raise RuntimeError(f"md5 mismatch for {member}")
        if inc == "genome" and not raw.startswith(b">"):
            raise RuntimeError("FASTA does not start with '>'")
        outs[inc] = (member, raw, suffix)
    return outs

def write_outputs(requested, outs, outdir):
    res = {}
    for inc, v in outs.items():
        if v is None:
            res[inc] = ""; continue
        member, raw, suffix = v
        final = os.path.join(outdir, "genomes", requested + suffix)
        tmp = final + f".tmp{os.getpid()}"
        with open(tmp, "wb") as fh:
            with gzip.GzipFile(fileobj=fh, mode="wb", mtime=0, compresslevel=6) as g:   # mtime=0 => deterministic bytes
                g.write(raw)
        os.replace(tmp, final)
        res[inc] = hashlib.sha256(open(final, "rb").read()).hexdigest()
    return res

def cmd_download(a):
    global LIMITER
    LIMITER = RateLimiter(a.rps)
    include = [i.strip() for i in a.include.split(",") if i.strip()]
    for i in include:
        if i not in INCLUDE_MAP: sys.exit(f"unknown --include {i}; choose from {list(INCLUDE_MAP)}")
    rows = list(csv.DictReader(open(os.path.join(a.outdir, "resolution.tsv")), delimiter="\t"))
    todo = [r for r in rows if r["status"] in ("ok", "replaced")]
    todo = [r for i, r in enumerate(todo) if i % a.nshards == a.shard]            # deterministic sharding
    os.makedirs(os.path.join(a.outdir, "genomes"), exist_ok=True)
    os.makedirs(os.path.join(a.outdir, "status"), exist_ok=True)
    sfile = os.path.join(a.outdir, "status", f"shard_{a.shard:04d}.tsv")
    done = {}
    if os.path.exists(sfile):                                                      # resume: keep previous successes
        for r in csv.DictReader(open(sfile), delimiter="\t"):
            if r["download"] == "ok" and os.path.exists(os.path.join(a.outdir, "genomes", r["requested"] + ".fna.gz")):
                done[r["requested"]] = r
    cols = ["requested", "resolved", "download", "error", "genome_sha256"] + [f"{i}_sha256" for i in include if i != "genome"]
    print(f"[download] shard {a.shard}/{a.nshards}: {len(todo)} assemblies, {len(done)} already done", file=sys.stderr)
    lock = threading.Lock()
    with open(sfile + ".new", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore"); w.writeheader()
        for r in done.values(): w.writerow(r)
        fh.flush()
        def work(r):
            rec = {"requested": r["requested"], "resolved": r["resolved"]}
            try:
                outs = download_one(r["resolved"], include, a.outdir)
                sh = write_outputs(r["requested"], outs, a.outdir)
                rec.update(download="ok", error="", genome_sha256=sh.get("genome", ""))
                for i in include:
                    if i != "genome": rec[f"{i}_sha256"] = sh.get(i, "")
            except Exception as e:
                rec.update(download="failed", error=str(e)[:300])
            return rec
        pending = [r for r in todo if r["requested"] not in done]
        with ThreadPoolExecutor(a.threads) as ex:
            futs = [ex.submit(work, r) for r in pending]
            for n, f in enumerate(as_completed(futs), 1):
                rec = f.result()
                with lock:
                    w.writerow(rec); fh.flush()
                if n % 50 == 0 or rec["download"] != "ok":
                    print(f"[download] {n}/{len(pending)} {rec['requested']} {rec['download']} {rec['error']}", file=sys.stderr)
    os.replace(sfile + ".new", sfile)
    nfail = sum(1 for _ in csv.DictReader(open(sfile), delimiter="\t") if _["download"] != "ok")
    print(f"[download] shard {a.shard} finished, {nfail} failed (re-run to retry)", file=sys.stderr)
    sys.exit(0)   # failures are recorded, not fatal: re-submit to retry only those

# ---------------------------------------------------------------- merge
def cmd_merge(a):
    res = list(csv.DictReader(open(os.path.join(a.outdir, "resolution.tsv")), delimiter="\t"))
    dl = {}
    sd = os.path.join(a.outdir, "status")
    for f in sorted(os.listdir(sd)) if os.path.isdir(sd) else []:
        if f.endswith(".tsv"):
            for r in csv.DictReader(open(os.path.join(sd, f)), delimiter="\t"):
                dl[r["requested"]] = r
    cols = RES_COLS + ["download", "download_error", "fna_path", "genome_sha256"]
    from collections import Counter
    cnt = Counter()
    with open(os.path.join(a.outdir, "manifest.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t"); w.writeheader()
        for r in res:
            d = dl.get(r["requested"])
            if r["status"] in ("ok", "replaced"):
                state = d["download"] if d else "pending"
            else:
                state = "skipped"
            r.update(download=state, download_error=(d or {}).get("error", ""),
                     fna_path=os.path.abspath(os.path.join(a.outdir, "genomes", r["requested"] + ".fna.gz")) if state == "ok" else "",
                     genome_sha256=(d or {}).get("genome_sha256", ""))
            w.writerow(r); cnt[(r["status"], state)] += 1
    with open(os.path.join(a.outdir, "summary.txt"), "w") as fh:
        for k, v in sorted(cnt.items()):
            fh.write(f"{k[0]}\t{k[1]}\t{v}\n")
    print(open(os.path.join(a.outdir, "summary.txt")).read())
    unfinished = sum(v for (s, d), v in cnt.items() if d in ("failed", "pending"))
    sys.exit(1 if unfinished else 0)

# ---------------------------------------------------------------- metadata (NCBI Datasets + BV-BRC)
BV_API = "https://www.bv-brc.org/api"
BV_LIMITER = RateLimiter(2.0)
BV_GENOME_FIELDS = [
    "genome_id", "genome_name", "assembly_accession", "species", "taxon_id", "strain", "serovar", "mlst", "other_typing",
    "collection_date", "collection_year", "isolation_country", "geographic_location", "geographic_group", "state_province",
    "latitude", "longitude", "host_name", "host_common_name", "isolation_source", "disease", "other_clinical",
    "antimicrobial_resistance", "antimicrobial_resistance_evidence", "genome_status", "genome_quality", "genome_length",
    "contigs", "contig_n50", "gc_content", "checkm_completeness", "checkm_contamination", "sequencing_platform",
    "sequencing_centers", "bioproject_accession", "biosample_accession", "sra_accession", "publication", "date_modified"]
BV_AMR_COLS = ["genome_id", "antibiotic", "resistant_phenotype", "evidence", "laboratory_typing_method",
               "laboratory_typing_method_version", "laboratory_typing_platform", "vendor", "testing_standard",
               "testing_standard_year", "measurement", "measurement_sign", "measurement_value", "measurement_unit",
               "computational_method", "computational_method_version", "computational_method_performance"]
NCBI_COLS = ["ncbi_accession", "ncbi_paired_accession", "ncbi_source_database", "ncbi_tax_id", "ncbi_organism", "ncbi_strain",
             "ncbi_assembly_level", "ncbi_assembly_status", "ncbi_assembly_name", "ncbi_release_date", "ncbi_submitter",
             "ncbi_sequencing_tech", "ncbi_assembly_method", "ncbi_bioproject", "ncbi_biosample",
             "ncbi_total_length", "ncbi_contigs", "ncbi_contig_n50", "ncbi_gc_percent", "ncbi_genome_coverage",
             "ncbi_protein_coding_genes", "ncbi_checkm_completeness", "ncbi_checkm_contamination",
             "ncbi_ani_status", "ncbi_ani_best_match_organism", "ncbi_ani_best_match_ani", "ncbi_wgs_project",
             "bs_collection_date", "bs_geo_loc_name", "bs_lat_lon", "bs_host", "bs_host_disease", "bs_isolation_source",
             "bs_strain", "bs_serotype", "bs_genotype", "bs_sample_name", "bs_collected_by",
             "ncbi_atypical", "ncbi_atypical_reasons"]
HARM_COLS = ["species", "collection_year", "country", "host", "isolation_source", "serotype", "mlst", "metadata_sources"]
META_COLS = (["requested", "status", "resolved", "resolution"] + HARM_COLS + NCBI_COLS
             + ["bvbrc_" + f for f in BV_GENOME_FIELDS]
             + ["bvbrc_match_via", "bvbrc_n_records", "bvbrc_amr_n_laboratory", "bvbrc_amr_n_computational"])


def _s(v):
    """Any JSON value -> single-line TSV-safe string (lists joined with ';')."""
    if v is None:
        return ""
    if isinstance(v, (list, tuple)):
        return ";".join(_s(x) for x in v if x not in (None, ""))
    if isinstance(v, dict):
        return json.dumps(v, sort_keys=True, ensure_ascii=False)
    return re.sub(r"[\t\r\n]+", " ", str(v)).strip()


def bs_value(bs, *names):
    """First non-empty BioSample value among `names`: flattened top-level keys first, then the attribute list."""
    for n in names:
        v = bs.get(n)
        if v not in (None, ""):
            return _s(v)
    want = {n.lower() for n in names}
    for at in bs.get("attributes", []) or []:
        if str(at.get("name", "")).lower() in want and at.get("value") not in (None, ""):
            return _s(at["value"])
    return ""


def flatten_ncbi(rep):
    """NCBI Datasets dataset_report -> flat dict (NCBI_COLS). Pure function."""
    org, ai, st = rep.get("organism", {}), rep.get("assembly_info", {}), rep.get("assembly_stats", {})
    ck, ani = rep.get("checkm_info", {}), rep.get("average_nucleotide_identity", {})
    bs = ai.get("biosample") or {}
    best = ani.get("best_ani_match") or {}
    inf = org.get("infraspecific_names") or {}
    genes = ((rep.get("annotation_info") or {}).get("stats") or {}).get("gene_counts") or {}
    row = {
        "ncbi_accession": rep.get("current_accession") or rep.get("accession"),
        "ncbi_paired_accession": rep.get("paired_accession"),
        "ncbi_source_database": str(rep.get("source_database", "")).replace("SOURCE_DATABASE_", ""),
        "ncbi_tax_id": org.get("tax_id"), "ncbi_organism": org.get("organism_name"),
        "ncbi_strain": inf.get("strain") or inf.get("isolate") or bs_value(bs, "strain"),
        "ncbi_assembly_level": ai.get("assembly_level"), "ncbi_assembly_status": ai.get("assembly_status"),
        "ncbi_assembly_name": ai.get("assembly_name"), "ncbi_release_date": ai.get("release_date"),
        "ncbi_submitter": ai.get("submitter"), "ncbi_sequencing_tech": ai.get("sequencing_tech"),
        "ncbi_assembly_method": ai.get("assembly_method"), "ncbi_bioproject": ai.get("bioproject_accession"),
        "ncbi_biosample": bs.get("accession"),
        "ncbi_total_length": st.get("total_sequence_length"), "ncbi_contigs": st.get("number_of_contigs"),
        "ncbi_contig_n50": st.get("contig_n50"), "ncbi_gc_percent": st.get("gc_percent"),
        "ncbi_genome_coverage": st.get("genome_coverage"), "ncbi_protein_coding_genes": genes.get("protein_coding"),
        "ncbi_checkm_completeness": ck.get("completeness"), "ncbi_checkm_contamination": ck.get("contamination"),
        "ncbi_ani_status": ani.get("taxonomy_check_status"), "ncbi_ani_best_match_organism": best.get("organism_name"),
        "ncbi_ani_best_match_ani": best.get("ani"),
        "ncbi_wgs_project": (rep.get("wgs_info") or {}).get("wgs_project_accession"),
        "bs_collection_date": bs_value(bs, "collection_date"), "bs_geo_loc_name": bs_value(bs, "geo_loc_name"),
        "bs_lat_lon": bs_value(bs, "lat_lon"), "bs_host": bs_value(bs, "host"),
        "bs_host_disease": bs_value(bs, "host_disease", "disease"),
        "bs_isolation_source": bs_value(bs, "isolation_source", "source"),
        "bs_strain": bs_value(bs, "strain"), "bs_serotype": bs_value(bs, "serotype", "serovar"),
        "bs_genotype": bs_value(bs, "genotype"), "bs_sample_name": bs_value(bs, "sample_name"),
        "bs_collected_by": bs_value(bs, "collected_by"),
        "ncbi_atypical": "true" if (ai.get("atypical") or {}).get("is_atypical") else "false",
        "ncbi_atypical_reasons": (ai.get("atypical") or {}).get("warnings") or [],
    }
    return {k: _s(v) for k, v in row.items()}


def flatten_bvbrc(rec):
    return {"bvbrc_" + f: _s(rec.get(f)) for f in BV_GENOME_FIELDS}


_MONTH = r"(?:0?[1-9]|1[0-2])"
def parse_year(txt):
    """Year from a collection date only when it is unambiguous (YYYY, YYYY-MM, YYYY-MM-DD, DD-Mon-YYYY); else ''."""
    t = (txt or "").strip()
    m = re.match(rf"^(\d{{4}})(?:[-/]{_MONTH}(?:[-/]\d{{1,2}})?)?$", t) or re.match(r"^\d{1,2}-[A-Za-z]{3}-(\d{4})$", t)
    return m.group(1) if m else ""


def harmonize(row):
    """Common columns; BV-BRC wins where it has a value (it curates country/host/MLST), NCBI/BioSample is the fallback."""
    g = lambda k: row.get(k, "")
    ncbi_country = g("bs_geo_loc_name").split(":")[0].strip()
    out = {
        "species": g("bvbrc_species") or g("ncbi_organism"),
        "collection_year": g("bvbrc_collection_year") or parse_year(g("bs_collection_date")),
        "country": g("bvbrc_isolation_country") or ncbi_country,
        "host": g("bvbrc_host_common_name") or g("bs_host"),
        "isolation_source": g("bvbrc_isolation_source") or g("bs_isolation_source"),
        "serotype": g("bvbrc_serovar") or g("bs_serotype"),
        "mlst": g("bvbrc_mlst") or g("bs_genotype"),
    }
    src = [n for n, has in (("ncbi", g("ncbi_accession")), ("bvbrc", g("bvbrc_genome_id"))) if has]
    out["metadata_sources"] = ";".join(src)
    return out


def bv_post(endpoint, rql, retries=6, timeout=180):
    """POST an RQL query to the BV-BRC data API. Same backoff policy as http_get.
    NOTE: deliberately separate from http_get so the NCBI api-key header is never sent to BV-BRC."""
    headers = {"User-Agent": UA, "Accept": "application/json",
               "Content-Type": "application/rqlquery+x-www-form-urlencoded"}
    last = None
    for attempt in range(retries):
        BV_LIMITER.wait()
        try:
            req = urllib.request.Request(f"{BV_API}/{endpoint}/", data=rql.encode(), headers=headers, method="POST")
            with urllib.request.urlopen(req, timeout=timeout) as r:
                body = r.read()
                return r.status, json.loads(body or b"[]")
        except urllib.error.HTTPError as e:
            body = e.read()
            if e.code == 429 or e.code >= 500:
                ra = e.headers.get("Retry-After")
                delay = float(ra) if ra and ra.isdigit() else min(2 ** attempt * 2, 120)
                last = f"HTTP {e.code}"
            else:
                return e.code, body
        except (urllib.error.URLError, http.client.HTTPException, TimeoutError, ConnectionError, OSError, json.JSONDecodeError) as e:
            delay, last = min(2 ** attempt * 2, 120), repr(e)
        time.sleep(delay + random.uniform(0, 1.5))
    raise RuntimeError(f"giving up on BV-BRC {endpoint} after {retries} attempts: {last}")


PHENO_COLS = ["sample", "antibiotic", "phenotype", "n_records"]
_PHENO_MAP = {"resistant": "Resistant", "r": "Resistant", "susceptible": "Susceptible", "s": "Susceptible",
              "intermediate": "Intermediate", "i": "Intermediate", "susceptible-dose dependent": "Intermediate",
              "susceptible dose dependent": "Intermediate", "sdd": "Intermediate",
              "nonsusceptible": "Nonsusceptible", "non-susceptible": "Nonsusceptible",
              "non susceptible": "Nonsusceptible", "ns": "Nonsusceptible"}


def normalise_phenotype(x):
    """BV-BRC resistant_phenotype -> Resistant|Intermediate|Susceptible|Nonsusceptible, or '' if unusable.
    Susceptible-dose dependent (SDD) is reported as Intermediate."""
    return _PHENO_MAP.get(re.sub(r"\s+", " ", str(x or "")).strip().lower(), "")


def collapse_phenotypes(rows):
    """Long BV-BRC AMR rows (dicts with requested, antibiotic, resistant_phenotype, evidence) ->
    one call per sample x antibiotic (PHENO_COLS).  Only laboratory-method rows are used; rows whose
    normalised phenotypes disagree give 'conflict'.  Pure function."""
    calls, n = {}, Counter()
    for r in rows:
        if "laborator" not in str(r.get("evidence", "")).lower():
            continue
        ph = normalise_phenotype(r.get("resistant_phenotype"))
        ab = re.sub(r"\s+", " ", str(r.get("antibiotic", ""))).strip().lower()
        if not ph or not ab or not r.get("requested"):
            continue
        key = (r["requested"], ab)
        calls.setdefault(key, set()).add(ph)
        n[key] += 1
    return [dict(sample=s, antibiotic=ab, phenotype=(next(iter(v)) if len(v) == 1 else "conflict"),
                 n_records=str(n[(s, ab)])) for (s, ab), v in sorted(calls.items())]


def metadata_targets(a):
    """-> list of dict(requested, lookup, resolved, status, resolution). `lookup` = the accession whose metadata is fetched."""
    if a.accessions:
        return [dict(requested=x, lookup=x, resolved=x, status="", resolution="") for x in read_accessions(a.accessions)]
    rp = os.path.join(a.outdir, "resolution.tsv")
    if not os.path.exists(rp):
        sys.exit(f"{rp} not found: run `resolve` first, or pass --accessions FILE")
    out = []
    for r in csv.DictReader(open(rp), delimiter="\t"):
        ok = r["status"] in ("ok", "replaced")
        out.append(dict(requested=r["requested"], lookup=r["resolved"] if ok else "", resolved=r["resolved"],
                        status=r["status"], resolution=r["resolution"]))
    return out


def cmd_metadata(a):
    global LIMITER, BV_LIMITER
    LIMITER, BV_LIMITER = RateLimiter(a.rps), RateLimiter(a.bvbrc_rps)
    sources = {x.strip() for x in a.sources.split(",") if x.strip()}
    if sources - {"ncbi", "bvbrc", "bvbrc_amr"}:
        sys.exit(f"unknown --sources {sorted(sources - {'ncbi', 'bvbrc', 'bvbrc_amr'})}; choose from ncbi,bvbrc,bvbrc_amr")
    if "bvbrc_amr" in sources:
        sources.add("bvbrc")                       # AMR rows are keyed by the BV-BRC genome_id
    os.makedirs(a.outdir, exist_ok=True)
    targets = metadata_targets(a)
    print(f"[metadata] {len(targets)} accessions; sources: {','.join(sorted(sources))}", file=sys.stderr)

    # ---- NCBI Datasets (assembly stats, CheckM, ANI, BioSample)
    reports = {}
    if "ncbi" in sources:
        want = sorted({t["lookup"] for t in targets if ACC_RE.match(t["lookup"] or "") and (ACC_RE.match(t["lookup"]).group(3))})
        reports = fetch_reports(want)
        print(f"[metadata] NCBI: {len(reports)}/{len(want)} accessions have a dataset_report", file=sys.stderr)
        if not a.no_biosample_attributes:
            with open(os.path.join(a.outdir, "biosample_attributes.tsv"), "w", newline="") as fh:
                w = csv.writer(fh, delimiter="\t"); w.writerow(["requested", "biosample", "attribute", "value"])
                for t in targets:
                    bs = ((reports.get(t["lookup"]) or {}).get("assembly_info", {}) or {}).get("biosample") or {}
                    seen = set()
                    for at in bs.get("attributes", []) or []:
                        key = (at.get("name"), at.get("value"))
                        if key not in seen and at.get("value") not in (None, ""):
                            seen.add(key); w.writerow([t["requested"], bs.get("accession", ""), _s(key[0]), _s(key[1])])

    # ---- BV-BRC genome table, matched on assembly_accession (requested, then resolved, then NCBI's GCA<->GCF counterpart)
    bv_by_acc = {}
    for t in targets:
        rep = reports.get(t["lookup"]) or {}
        t["cands"] = [x for x in dict.fromkeys([t["requested"], t["lookup"], rep.get("paired_accession", "")]) if x and ACC_RE.match(x)]
    if "bvbrc" in sources:
        cands = sorted({x for t in targets for x in t["cands"]})
        sel = ",".join(BV_GENOME_FIELDS)
        for n, batch in enumerate(chunks(cands, a.bvbrc_batch), 1):
            lim = len(batch) * 3
            st, recs = bv_post("genome", f"in(assembly_accession,({','.join(batch)}))&select({sel})&limit({lim})")
            if st != 200 or not isinstance(recs, list):
                raise RuntimeError(f"BV-BRC genome query HTTP {st}: {str(recs)[:200]}")
            if len(recs) >= lim:
                print(f"[metadata] WARNING: BV-BRC batch {n} hit its row limit ({lim}); some records may be missing", file=sys.stderr)
            for r in recs:
                bv_by_acc.setdefault(r.get("assembly_accession", ""), []).append(r)
            if n % 20 == 0:
                print(f"[metadata] BV-BRC genome batch {n}", file=sys.stderr, flush=True)

    rows = []
    for t in targets:
        row = {c: "" for c in META_COLS}
        row.update(requested=t["requested"], status=t["status"], resolved=t["resolved"], resolution=t["resolution"])
        rep = reports.get(t["lookup"])
        if rep:
            row.update(flatten_ncbi(rep))
        for via, acc in zip(("requested", "resolved", "paired"), (t["requested"], t["lookup"], (rep or {}).get("paired_accession", ""))):
            recs = bv_by_acc.get(acc) if acc else None
            if recs:
                recs = sorted(recs, key=lambda r: r.get("date_modified", ""), reverse=True)
                row.update(flatten_bvbrc(recs[0]), bvbrc_match_via=via, bvbrc_n_records=str(len(recs)))
                break
        row.update(harmonize(row))
        rows.append(row)

    # ---- BV-BRC AMR phenotypes (laboratory measurements AND computational predictions; see the `evidence` column)
    if "bvbrc_amr" in sources:
        gid2req = {}
        for r in rows:
            if r["bvbrc_genome_id"]:
                gid2req.setdefault(r["bvbrc_genome_id"], []).append(r["requested"])
        counts, pheno_rows = {}, []
        with open(os.path.join(a.outdir, "bvbrc_amr_phenotypes.tsv"), "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t"); w.writerow(["requested"] + BV_AMR_COLS)
            for n, batch in enumerate(chunks(sorted(gid2req), 50), 1):
                offset, page = 0, 5000
                while True:
                    st, recs = bv_post("genome_amr", f"in(genome_id,({','.join(batch)}))&limit({page},{offset})")
                    if st != 200 or not isinstance(recs, list):
                        raise RuntimeError(f"BV-BRC genome_amr query HTTP {st}: {str(recs)[:200]}")
                    for rec in recs:
                        ev = "laboratory" if "laborator" in str(rec.get("evidence", "")).lower() else "computational"
                        for req in gid2req.get(rec.get("genome_id"), []):
                            w.writerow([req] + [_s(rec.get(c)) for c in BV_AMR_COLS])
                            counts[(req, ev)] = counts.get((req, ev), 0) + 1
                            if ev == "laboratory":    # only lab rows feed phenotypes_collapsed.tsv
                                pheno_rows.append(dict(requested=req, antibiotic=_s(rec.get("antibiotic")),
                                                       resistant_phenotype=_s(rec.get("resistant_phenotype")),
                                                       evidence=_s(rec.get("evidence"))))
                    if len(recs) < page:
                        break
                    offset += page
                if n % 20 == 0:
                    print(f"[metadata] BV-BRC AMR batch {n}", file=sys.stderr, flush=True)
        with open(os.path.join(a.outdir, "phenotypes_collapsed.tsv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, PHENO_COLS, delimiter="\t", lineterminator="\n"); w.writeheader()
            w.writerows(collapse_phenotypes(pheno_rows))
        for r in rows:
            r["bvbrc_amr_n_laboratory"] = str(counts.get((r["requested"], "laboratory"), 0)) if r["bvbrc_genome_id"] else ""
            r["bvbrc_amr_n_computational"] = str(counts.get((r["requested"], "computational"), 0)) if r["bvbrc_genome_id"] else ""

    tmp = os.path.join(a.outdir, "metadata.tsv.tmp")
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, META_COLS, delimiter="\t", extrasaction="ignore"); w.writeheader(); w.writerows(rows)
    os.replace(tmp, os.path.join(a.outdir, "metadata.tsv"))

    # ---- summary + provenance
    from collections import Counter
    n = len(rows)
    lines = [f"accessions\t{n}",
             f"with NCBI record\t{sum(1 for r in rows if r['ncbi_accession'])}",
             f"with BV-BRC record\t{sum(1 for r in rows if r['bvbrc_genome_id'])}",
             "BV-BRC matched via\t" + ", ".join(f"{k}={v}" for k, v in sorted(Counter(r['bvbrc_match_via'] for r in rows if r['bvbrc_genome_id']).items())),
             "completeness of harmonised fields (% of accessions non-empty):"]
    for c in HARM_COLS[:-1]:
        lines.append(f"  {c}\t{100 * sum(1 for r in rows if r[c]) / max(n, 1):.1f}")
    lines.append("top species:")
    for sp_, k in Counter(r["species"] or "(none)" for r in rows).most_common(15):
        lines.append(f"  {sp_}\t{k}")
    open(os.path.join(a.outdir, "metadata_summary.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    prov = dict(date_utc=dt.datetime.utcnow().isoformat() + "Z", ncbi_api=API, bvbrc_api=BV_API, sources=sorted(sources),
                input=os.path.abspath(a.accessions) if a.accessions else os.path.abspath(os.path.join(a.outdir, "resolution.tsv")),
                script_sha256=hashlib.sha256(open(__file__, "rb").read()).hexdigest())
    json.dump(prov, open(os.path.join(a.outdir, "metadata_provenance.json"), "w"), indent=2)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest="cmd", required=True)
    r = sp.add_parser("resolve"); r.add_argument("accessions"); r.add_argument("outdir")
    r.add_argument("--replacement", choices=["any", "none"], default="any",
                   help="any: substitute retired accessions with their live successor/counterpart (flagged in manifest); none: just report them")
    d = sp.add_parser("download"); d.add_argument("outdir")
    d.add_argument("--include", default="genome", help="comma list of: " + ",".join(INCLUDE_MAP))
    d.add_argument("--shard", type=int, default=int(os.environ.get("SLURM_ARRAY_TASK_ID", 0)))
    d.add_argument("--nshards", type=int, default=1)
    d.add_argument("--threads", type=int, default=2)
    d.add_argument("--rps", type=float, default=3.0, help="max requests/s for THIS process (keep sum over shards <=5, or <=10 with NCBI_API_KEY)")
    m = sp.add_parser("merge"); m.add_argument("outdir")
    t = sp.add_parser("metadata", help="collect NCBI Datasets + BV-BRC metadata for the accessions (writes OUT/metadata.tsv)")
    t.add_argument("outdir", help="same OUT as resolve/download; uses OUT/resolution.tsv unless --accessions is given")
    t.add_argument("--accessions", help="plain-text accession list; bypasses resolution.tsv (metadata is then looked up for these exact accessions)")
    t.add_argument("--sources", default="ncbi,bvbrc", help="comma list of: ncbi, bvbrc, bvbrc_amr (BV-BRC AMR phenotypes -> bvbrc_amr_phenotypes.tsv)")
    t.add_argument("--rps", type=float, default=3.0, help="max NCBI requests/s (<=5, or <=10 with NCBI_API_KEY)")
    t.add_argument("--bvbrc-rps", type=float, default=2.0, help="max BV-BRC requests/s")
    t.add_argument("--bvbrc-batch", type=int, default=100, help="accessions per BV-BRC genome query")
    t.add_argument("--no-biosample-attributes", action="store_true", help="skip writing OUT/biosample_attributes.tsv (all BioSample attributes, long format)")
    a = p.parse_args()
    {"resolve": cmd_resolve, "download": cmd_download, "merge": cmd_merge, "metadata": cmd_metadata}[a.cmd](a)

if __name__ == "__main__":
    main()
