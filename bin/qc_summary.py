#!/usr/bin/env python3
"""
qc_summary.py - fast, species-aware post-download QC calls for bacterial assemblies (any species).

Inputs
  --manifest     fetch/genome_manifest.tsv (rows with a non-empty fna_path are assessed; key = requested = sample)
  --seqkit       one or more `seqkit stats -a -T` tables (columns file, num_seqs, sum_len, N50, GC(%), sum_n;
                 older seqkit without sum_n: run it with `-G Nn` so that sum_gap counts N bases)
  --candidates   discover/candidates.tsv (reported CheckM, tier, ANI status, atypical flag, species; optional)
  --metadata     metadata/metadata.tsv from `fetch_genomes.py metadata` (fallback for the same fields; optional)
  --checkm2      zero or more CheckM2 quality_report.tsv files (Name, Completeness, Contamination)
  --skani        zero or more `skani dist` outputs against one species reference (--skani-ref names it)
Merging of completeness/contamination (--checkm2-mode)
  missing  reported CheckM (NCBI, else BV-BRC) where available, CheckM2 for the rest        -> checkm_source
  all      CheckM2 where available, reported values only as fallback                         reported|checkm2|none
  none     reported values only
Checks (fail_reasons labels, docs/CONTRACT.md):
  completeness, contamination, no_checkm, contigs, n50, n_fraction,
  length  (|length / species median - 1| > --length-tolerance),  gc (|GC - species median GC| > --gc-tolerance),
  skani_species (ANI < --skani-min-ani or query AF < --skani-min-af, or no skani hit), ani_failed (NCBI ANI check),
  atypical (NCBI atypical flag), species_filter (--target-species / --include-species / --exclude-species)
  Species medians come from the reported genome_length / gc_percent of high + medium_high candidates of the same
  species (discover/candidates.tsv) when >= --min-species-n exist, else from the downloaded genomes themselves
  (>= --min-species-n), else the length/gc checks are not applied (columns left empty).
Outputs (--outdir, default .)
  qc_summary.tsv, qc_pass.tsv (sample, species, species_key), species_summary.tsv, qc_report.txt
  --write-checkm2-todo FILE: only write the samples that need CheckM2 under --checkm2-mode, then exit.
"""
import argparse, csv, os, re, statistics, sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
from discover_assemblies import (assign_tier, fnum, fmt_num, normalise_species, same_species,  # noqa: E402
                                 species_key, truthy, write_tsv)

QC_COLS = ["sample", "species", "species_key", "tier", "checkm_source", "completeness", "contamination", "n_contigs",
           "n50", "length", "gc", "n_fraction", "length_ratio", "gc_delta", "skani_ani", "skani_af", "skani_ref",
           "ani_status", "qc_status", "fail_reasons"]
FAIL_LABELS = ["completeness", "contamination", "contigs", "n50", "length", "gc", "n_fraction", "skani_species",
               "ani_failed", "atypical", "species_filter", "no_checkm"]
GOOD_REF_TIERS = {"high", "medium_high"}


# ------------------------------------------------------------------------------------------------ readers
def norm_name(x):
    """Path or FASTA name -> sample id (basename without .gz/.fna/.fasta/.fa)."""
    b = os.path.basename((x or "").strip())
    for ext in (".gz", ".fna", ".fasta", ".fas", ".fa"):
        if b.endswith(ext):
            b = b[: -len(ext)]
    return b


def read_tsv(p):
    """TSV -> list of dicts with stripped keys/values."""
    with open(p, newline="") as fh:
        return [{(k or "").strip(): (v or "").strip() for k, v in r.items()} for r in csv.DictReader(fh, delimiter="\t")]


def read_seqkit(paths):
    """seqkit stats -a -T tables -> {sample: dict(n_contigs, length, n50, gc, n_fraction)}."""
    out = {}
    for p in paths:
        for r in read_tsv(p):
            L = fnum(r.get("sum_len"))
            gaps = fnum(r.get("sum_n")) if r.get("sum_n", "") != "" else fnum(r.get("sum_gap"))
            out[norm_name(r.get("file"))] = dict(
                n_contigs=fnum(r.get("num_seqs")), length=L, n50=fnum(r.get("N50")), gc=fnum(r.get("GC(%)")),
                n_fraction=(gaps / L) if (gaps is not None and L) else None)
    return out


def read_checkm2(paths):
    """CheckM2 quality_report.tsv files -> {sample: (completeness, contamination)}."""
    out = {}
    for p in paths:
        for r in read_tsv(p):
            c, x = fnum(r.get("Completeness")), fnum(r.get("Contamination"))
            if c is not None and x is not None:
                out[norm_name(r.get("Name"))] = (c, x)
    return out


def read_skani(paths):
    """skani dist outputs -> {sample: (ani, query_af, ref_name)}; best ANI per query."""
    out = {}
    for p in paths:
        for r in read_tsv(p):
            q = norm_name(r.get("Query_file"))
            ani, af = fnum(r.get("ANI")), fnum(r.get("Align_fraction_query"))
            if ani is None:
                continue
            if q not in out or ani > out[q][0]:
                out[q] = (ani, af, norm_name(r.get("Ref_file")))
    return out


def reported_from_candidate(c):
    """candidates.tsv row -> dict of reported fields used by QC."""
    return dict(completeness=fnum(c.get("checkm_completeness")), contamination=fnum(c.get("checkm_contamination")),
                tier=c.get("tier", ""), ani_status=c.get("ani_status", ""), atypical=truthy(c.get("atypical")),
                species=c.get("species", "") or normalise_species(c.get("organism", "")))


def reported_from_metadata(m, target, tier_thr):
    """metadata.tsv row (fetch_genomes.py META_COLS) -> same dict; tier recomputed from the reported metrics."""
    comp, cont = fnum(m.get("ncbi_checkm_completeness")), fnum(m.get("ncbi_checkm_contamination"))
    if comp is None or cont is None:
        comp, cont = fnum(m.get("bvbrc_checkm_completeness")), fnum(m.get("bvbrc_checkm_contamination"))
        if comp is None or cont is None:
            comp = cont = None
    atyp = truthy(m.get("ncbi_atypical"))
    sp = normalise_species(m.get("ncbi_organism") or m.get("species") or m.get("bvbrc_species"))
    c = dict(atypical=atyp, is_mag="metagenom" in m.get("ncbi_atypical_reasons", "").lower(),
             ani_status=m.get("ncbi_ani_status", ""), species=sp,
             assembly_level=m.get("ncbi_assembly_level", ""), checkm_completeness=comp, checkm_contamination=cont,
             n_contigs=m.get("ncbi_contigs") or m.get("bvbrc_contigs"),
             contig_n50=m.get("ncbi_contig_n50") or m.get("bvbrc_contig_n50"))
    tier, _ = assign_tier(c, target, tier_thr)
    return dict(completeness=comp, contamination=cont, tier=tier, ani_status=c["ani_status"], atypical=atyp, species=sp)


# ------------------------------------------------------------------------------------------------ pure logic
def merge_checkm(reported, checkm2, mode):
    """(completeness, contamination, checkm_source) from reported values and CheckM2 under `mode`."""
    rep_ok = reported[0] is not None and reported[1] is not None
    if mode == "all" and checkm2:
        return checkm2[0], checkm2[1], "checkm2"
    if mode in ("missing", "all") and not rep_ok and checkm2:
        return checkm2[0], checkm2[1], "checkm2"
    if rep_ok:
        return reported[0], reported[1], "reported"
    return None, None, "none"


def needs_checkm2(reported, mode):
    """True when CheckM2 should run for a genome under `mode`."""
    if mode == "all":
        return True
    if mode == "missing":
        return reported[0] is None or reported[1] is None
    return False


def species_reference(cands, downloaded, min_n):
    """{species_key: (median_length, median_gc, source, n)} from candidates (preferred) or downloaded genomes."""
    by_c = defaultdict(lambda: ([], []))
    for c in cands:
        if c.get("tier") in GOOD_REF_TIERS:
            k = species_key(c.get("species") or normalise_species(c.get("organism", "")))
            L, g = fnum(c.get("genome_length")), fnum(c.get("gc_percent"))
            if L and g:
                by_c[k][0].append(L)
                by_c[k][1].append(g)
    by_d = defaultdict(lambda: ([], []))
    for k, L, g in downloaded:
        if L and g:
            by_d[k][0].append(L)
            by_d[k][1].append(g)
    ref = {}
    for k in set(by_c) | set(by_d):
        for src, d in (("candidates", by_c), ("downloaded", by_d)):
            if len(d[k][0]) >= min_n:
                ref[k] = (statistics.median(d[k][0]), statistics.median(d[k][1]), src, len(d[k][0]))
                break
    return ref


def fail_reasons(r, a):
    """List of contract fail labels for one assembled QC record `r` under thresholds `a`."""
    why = []
    if r["completeness"] is None:
        if not a.allow_missing_checkm:
            why.append("no_checkm")
    else:
        if r["completeness"] < a.min_completeness:
            why.append("completeness")
        if r["contamination"] > a.max_contamination:
            why.append("contamination")
    if r["n_contigs"] is None or r["n_contigs"] > a.max_contigs:
        why.append("contigs")
    if a.min_n50 and (r["n50"] is None or r["n50"] < a.min_n50):
        why.append("n50")
    if r["length"] is None or (r["length_ratio"] is not None and abs(r["length_ratio"] - 1) > a.length_tolerance):
        why.append("length")
    if r["gc_delta"] is not None and abs(r["gc_delta"]) > a.gc_tolerance:
        why.append("gc")
    if r["n_fraction"] is not None and r["n_fraction"] > a.max_n_fraction:
        why.append("n_fraction")
    if r["skani_run"] and (r["skani_ani"] is None or r["skani_ani"] < a.skani_min_ani
                           or (r["skani_af"] or 0) < a.skani_min_af):
        why.append("skani_species")
    if a.fail_ani_mismatch and str(r["ani_status"]).strip().lower() == "failed":
        why.append("ani_failed")
    if r["atypical"] and not a.allow_atypical:
        why.append("atypical")
    if species_filtered(r["species"], a):
        why.append("species_filter")
    return why


def species_filtered(sp, a):
    """True if the species fails --target-species / --include-species / --exclude-species."""
    if not sp:
        return bool(a.target_species or a.include_species)
    if a.target_species and not same_species(sp, a.target_species):
        return True
    if a.include_species and not re.search(a.include_species, sp):
        return True
    if a.exclude_species and re.search(a.exclude_species, sp):
        return True
    return False


# ------------------------------------------------------------------------------------------------ main
def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--seqkit", nargs="*", default=[])
    ap.add_argument("--candidates")
    ap.add_argument("--metadata")
    ap.add_argument("--checkm2", nargs="*", default=[])
    ap.add_argument("--checkm2-mode", choices=["missing", "all", "none"], default="missing")
    ap.add_argument("--skani", nargs="*", default=[])
    ap.add_argument("--skani-ref", default="", help="reference name; enables the skani_species check")
    ap.add_argument("--skani-min-ani", type=float, default=95)
    ap.add_argument("--skani-min-af", type=float, default=50)
    ap.add_argument("--min-completeness", type=float, default=90)
    ap.add_argument("--max-contamination", type=float, default=5)
    ap.add_argument("--max-contigs", type=int, default=500)
    ap.add_argument("--min-n50", type=float, default=20000)
    ap.add_argument("--length-tolerance", type=float, default=0.25)
    ap.add_argument("--gc-tolerance", type=float, default=1.5, help="percentage points")
    ap.add_argument("--max-n-fraction", type=float, default=0.05)
    ap.add_argument("--min-species-n", type=int, default=10, help="min genomes for a species median")
    ap.add_argument("--target-species", default="")
    ap.add_argument("--include-species", default="")
    ap.add_argument("--exclude-species", default="")
    ap.add_argument("--fail-ani-mismatch", default="true", help="true/false: fail NCBI ANI check 'Failed'")
    ap.add_argument("--allow-atypical", action="store_true")
    ap.add_argument("--allow-missing-checkm", action="store_true", help="do not fail genomes with no CheckM value")
    ap.add_argument("--high-min-completeness", type=float, default=95)
    ap.add_argument("--high-max-contamination", type=float, default=2)
    ap.add_argument("--high-max-contigs", type=int, default=200)
    ap.add_argument("--write-checkm2-todo", metavar="FILE")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--allow-no-pass", action="store_true", help="exit 0 even if no genome passes")
    a = ap.parse_args(argv)
    a.fail_ani_mismatch = truthy(a.fail_ani_mismatch)
    a.skani_ref = norm_name(a.skani_ref) if a.skani_ref else ""
    return a


def load_reported(a, samples):
    """{sample: reported dict} from candidates.tsv, falling back to metadata.tsv, plus the candidate rows."""
    tier_thr = dict(high_min_completeness=a.high_min_completeness, high_max_contamination=a.high_max_contamination,
                    high_max_contigs=a.high_max_contigs, min_completeness=a.min_completeness,
                    max_contamination=a.max_contamination, max_contigs=a.max_contigs, min_n50=a.min_n50,
                    allow_atypical=a.allow_atypical)
    cands = read_tsv(a.candidates) if a.candidates and os.path.exists(a.candidates) else []
    by_acc = {}
    for c in cands:
        by_acc[c["accession"]] = c
        if c.get("paired_accession"):
            by_acc.setdefault(c["paired_accession"], c)
    meta = {}
    if a.metadata and os.path.exists(a.metadata):
        meta = {m.get("requested", ""): m for m in read_tsv(a.metadata)}
    rep = {}
    for s in samples:
        if s in by_acc:
            rep[s] = reported_from_candidate(by_acc[s])
            if (rep[s]["completeness"] is None) and s in meta:       # candidates had none: try metadata
                alt = reported_from_metadata(meta[s], a.target_species or None, tier_thr)
                rep[s].update(completeness=alt["completeness"], contamination=alt["contamination"])
        elif s in meta:
            rep[s] = reported_from_metadata(meta[s], a.target_species or None, tier_thr)
        else:
            rep[s] = dict(completeness=None, contamination=None, tier="", ani_status="", atypical=False, species="")
    return rep, cands


def main(argv=None):
    a = parse_args(argv)
    man = [r for r in read_tsv(a.manifest) if r.get("fna_path")]
    samples = sorted({r["requested"] for r in man})
    organism = {r["requested"]: r.get("organism", "") for r in man}
    reported, cands = load_reported(a, samples)

    if a.write_checkm2_todo:
        todo = [s for s in samples if needs_checkm2((reported[s]["completeness"], reported[s]["contamination"]),
                                                    a.checkm2_mode)]
        with open(a.write_checkm2_todo, "w") as fh:
            fh.write("".join(s + "\n" for s in todo))
        print(f"[qc] checkm2_mode={a.checkm2_mode}: {len(todo)}/{len(samples)} genomes need CheckM2", file=sys.stderr)
        return

    sk, ck2, skani = read_seqkit(a.seqkit), read_checkm2(a.checkm2), read_skani(a.skani)
    recs = []
    for s in samples:
        rp, q = reported[s], sk.get(s, {})
        sp = rp["species"] or normalise_species(organism.get(s, ""))
        comp, cont, src = merge_checkm((rp["completeness"], rp["contamination"]), ck2.get(s), a.checkm2_mode)
        sa = skani.get(s)
        recs.append(dict(sample=s, species=sp, species_key=species_key(sp), tier=rp["tier"], checkm_source=src,
                         completeness=comp, contamination=cont, n_contigs=q.get("n_contigs"), n50=q.get("n50"),
                         length=q.get("length"), gc=q.get("gc"), n_fraction=q.get("n_fraction"),
                         skani_ani=sa[0] if sa else None, skani_af=sa[1] if sa else None,
                         skani_ref=(sa[2] if sa else a.skani_ref) if a.skani_ref else "",
                         skani_run=bool(a.skani_ref), ani_status=rp["ani_status"], atypical=rp["atypical"]))

    ref = species_reference(cands, [(r["species_key"], r["length"], r["gc"]) for r in recs], a.min_species_n)
    reasons = Counter()
    for r in recs:
        m = ref.get(r["species_key"])
        r["length_ratio"] = (r["length"] / m[0]) if (m and r["length"]) else None
        r["gc_delta"] = (r["gc"] - m[1]) if (m and r["gc"] is not None) else None
        why = fail_reasons(r, a)
        r["qc_status"] = "fail" if why else "pass"
        r["fail_reasons"] = ";".join(why)
        reasons.update(why)

    os.makedirs(a.outdir, exist_ok=True)
    fmt = dict(completeness=2, contamination=2, n_contigs=0, n50=0, length=0, gc=2, n_fraction=5, length_ratio=4,
               gc_delta=3, skani_ani=2, skani_af=2)
    rows = [{k: (fmt_num(r[k], fmt[k]) if k in fmt else r[k]) for k in QC_COLS} for r in recs]
    write_tsv(os.path.join(a.outdir, "qc_summary.tsv"), QC_COLS, rows)
    write_tsv(os.path.join(a.outdir, "qc_pass.tsv"), ["sample", "species", "species_key"],
              [r for r in recs if r["qc_status"] == "pass"])
    by = defaultdict(lambda: [0, 0])
    for r in recs:
        by[(r["species"], r["species_key"])][0] += 1
        by[(r["species"], r["species_key"])][1] += r["qc_status"] == "pass"
    sp_rows = []
    for (sp, k), (n, p) in sorted(by.items(), key=lambda x: (-x[1][0], x[0][1])):
        m = ref.get(k)
        sp_rows.append(dict(species=sp, species_key=k, n_genomes=n, n_pass=p,
                            median_length=fmt_num(m[0], 0) if m else "", median_gc=fmt_num(m[1], 3) if m else "",
                            reference=m[2] if m else "", n_reference=m[3] if m else "",
                            length_check_applied="yes" if m else "no"))
    write_tsv(os.path.join(a.outdir, "species_summary.tsv"),
              ["species", "species_key", "n_genomes", "n_pass", "median_length", "median_gc", "reference",
               "n_reference", "length_check_applied"], sp_rows)
    npass = sum(r["qc_status"] == "pass" for r in recs)
    rep = [f"genomes assessed\t{len(recs)}", f"pass\t{npass}", f"fail\t{len(recs) - npass}", f"species\t{len(by)}",
           f"species with length/GC reference (n>={a.min_species_n})\t{len(ref)}",
           f"checkm2_mode\t{a.checkm2_mode}", "checkm_source:"]
    rep += [f"  {k}\t{v}" for k, v in sorted(Counter(r["checkm_source"] for r in recs).items())]
    rep += [f"skani_reference\t{a.skani_ref or '(not run)'}", "", "fail reasons (a genome can have several):"]
    rep += [f"  {k}\t{reasons[k]}" for k in FAIL_LABELS if reasons[k]]
    rep += ["", "thresholds:"] + [f"  {k}\t{getattr(a, k)}" for k in (
        "min_completeness", "max_contamination", "max_contigs", "min_n50", "length_tolerance", "gc_tolerance",
        "max_n_fraction", "skani_min_ani", "skani_min_af", "min_species_n", "fail_ani_mismatch", "allow_atypical",
        "allow_missing_checkm", "target_species", "include_species", "exclude_species")]
    with open(os.path.join(a.outdir, "qc_report.txt"), "w") as fh:
        fh.write("\n".join(rep) + "\n")
    print("\n".join(rep))
    if npass == 0 and not a.allow_no_pass:
        sys.exit("[qc] no genome passed QC - check thresholds / inputs")


if __name__ == "__main__":
    main()
