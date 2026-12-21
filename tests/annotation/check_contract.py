#!/usr/bin/env python3
"""Validate pipeline output tables against docs/CONTRACT.md (header, column order, value domains).

Usage
  check_contract.py PATH [PATH ...] [--require amrfinder_hits.tsv,rgi_hits.tsv] [--max-errors 10]
PATH is a file or a directory (searched recursively).  Every file whose basename matches a known schema is checked;
other files are ignored.  Exit status 1 if any checked file fails or a --require'd table is missing.

General rules (all tables): UTF-8, tab-separated, one header, `\\n` line ends (no `\\r`), every row as wide as the
header, unique column names, no `NA`/`None`/`NaN`/`null` cells and no `-` outside the `strand` column, booleans
`true`/`false`, `;`-lists without spaces around items.

Known schemas: amrfinder_hits/rgi_hits, *_presence, *_class_presence, *_genome_summary, genomad_elements,
genomad_genome_summary, amr_locations, gene/class_concordance, discordant_calls, qc_summary, qc_pass,
phenotypes_collapsed, candidates, PAN-GWES *.samples/*.sample_weights/*.gwes_pairs.  Standard library only; reusable by every track.
"""
import argparse
import os
import re
import sys

CLASSES = ["aminoglycoside", "beta-lactam", "carbapenem", "cephalosporin", "colistin", "fosfomycin", "fusidic-acid",
           "glycopeptide", "lincosamide", "macrolide", "mupirocin", "nitrofuran", "oxazolidinone", "phenicol",
           "pleuromutilin", "quinolone", "rifamycin", "streptogramin", "streptothricin", "sulfonamide", "tetracycline",
           "trimethoprim", "efflux-multidrug", "other"]
# NCBI assembly accessions, or BioSample accessions (AllTheBacteria assemblies are named by their BioSample)
ACCESSION = re.compile(r"^(GC[AF]_\d{9}\.\d+|SAM(N|EA|D)\d+)$")
BAD_CELLS = {"na", "none", "nan", "null"}
# (column, value) where the word is a documented level, not a missing value
ENUM_WORDS = {("checkm_source", "none"), ("evidence_grade", "none"), ("ruleset", "none"),
              ("sample_project_source", "none")}
AMR_METHODS = re.compile(r"^(ALLELE|EXACT|BLAST|PARTIAL|PARTIAL_CONTIG_END|POINT|POINT_DISRUPT|INTERNAL_STOP)[XPN]?$|^HMM$")


# ----------------------------------------------------------------------------------------------- value checks
def is_int(v):
    """Non-negative or negative integer string."""
    return re.fullmatch(r"-?\d+", v) is not None


def is_num(v):
    """Float string (no NA)."""
    try:
        float(v)
        return v.strip().lower() not in ("nan", "inf", "-inf")
    except ValueError:
        return False


def chk(kind, *args, optional=False):
    """Build a validator: returns an error message or None.  optional=True also accepts ''."""
    def f(v):
        if v == "":
            return None if optional else "empty"
        if kind == "int" and not is_int(v):
            return "not an integer"
        if kind == "num" and not is_num(v):
            return "not a number"
        if kind == "pct" and not (is_num(v) and 0 <= float(v) <= 1000):
            return "not a percentage"
        if kind == "bool" and v not in ("true", "false"):
            return "not true/false"
        if kind == "enum" and v not in args[0]:
            return f"not in {sorted(args[0])}"
        if kind == "list":
            items = v.split(";")
            if any(x != x.strip() or x == "" for x in items):
                return "malformed ';' list (spaces or empty items)"
            if args and args[0] is not None and any(x not in args[0] for x in items):
                return f"list item outside {sorted(args[0])[:6]}..."
        if kind == "accession" and not ACCESSION.match(v):
            return "not a GCA_/GCF_ (or BioSample) accession"
        if kind == "regex" and not re.fullmatch(args[0], v):
            return f"does not match {args[0]}"
        if kind == "01" and v not in ("0", "1"):
            return "not 0/1"
        return None
    return f


S, OPT = chk("str"), chk("str", optional=True)
INT, INT_O = chk("int"), chk("int", optional=True)
NUM_O, PCT_O = chk("num", optional=True), chk("pct", optional=True)
BOOL, ACC = chk("bool"), chk("accession")
CLASS_LIST_O = chk("list", set(CLASSES), optional=True)

HIT_COLS = {"sample": ACC, "tool": chk("enum", {"AMRFinderPlus", "RGI"}), "gene": S, "gene_key": chk("regex", r"[a-z0-9]+"),
            "drug_class": CLASS_LIST_O, "tool_class": OPT, "mechanism": chk("enum", {"gene", "point", "rrna"}),
            "scope": chk("enum", {"core", "plus", "intrinsic"}), "contig": OPT, "start": INT_O, "end": INT_O,
            "strand": chk("enum", {"+", "-"}, optional=True), "identity": PCT_O, "coverage": PCT_O, "evidence": OPT,
            "passes_filter": BOOL,
            "filter_reason": chk("enum", {"loose", "identity", "coverage", "variant_other_genus", "intrinsic",
                                          "plus_scope", "partial_method", "not_amr_type"}, optional=True)}
SUMMARY = {"sample": ACC, "n_hits": INT, "n_genes": INT, "n_classes": INT, "classes": CLASS_LIST_O,
           "genes": chk("list", None, optional=True), "multidrug_3plus": BOOL}
SCHEMAS = {
    "hits": HIT_COLS,
    "genome_summary": SUMMARY,
    "genomad_elements.tsv": {
        "sample": ACC, "element_id": S, "contig": S, "element_class": chk("enum", {"plasmid", "provirus", "virus"}),
        "topology": OPT, "start": INT, "end": INT, "length": INT, "score": NUM_O, "fdr": NUM_O, "n_genes": INT_O,
        "n_hallmarks": INT_O, "marker_enrichment": NUM_O, "conjugation_genes": chk("list", None, optional=True),
        "amr_genes": chk("list", None, optional=True), "taxonomy": chk("list", None, optional=True), "replicon": OPT},
    "genomad_genome_summary.tsv": {
        "sample": ACC, "n_plasmid": INT, "n_provirus": INT, "n_virus": INT, "plasmid_bp": INT, "provirus_bp": INT,
        "virus_bp": INT, "n_conjugative_plasmids": INT, "status": chk("enum", {"ok", "failed"})},
    "amr_locations.tsv": {
        "sample": ACC, "tool": chk("enum", {"AMRFinderPlus", "RGI"}), "gene": S, "gene_key": chk("regex", r"[a-z0-9]+"),
        "drug_class": CLASS_LIST_O, "contig": S, "start": INT, "end": INT,
        "location": chk("enum", {"chromosome", "plasmid", "provirus", "virus"}), "element_id": OPT},
    "class_concordance.tsv": {
        "drug_class": chk("enum", set(CLASSES)), "n_both": INT, "n_rgi_only": INT, "n_amrfinder_only": INT,
        "n_neither": INT, "n_genomes": INT, "agreement_pct": PCT_O, "kappa": NUM_O},
    "gene_concordance.tsv": {
        "gene_key": chk("regex", r"[a-z0-9]+"), "rgi_names": OPT, "amrfinder_names": OPT, "n_both": INT,
        "n_rgi_only": INT, "n_amrfinder_only": INT, "n_neither": INT, "kappa": NUM_O},
    "discordant_calls.tsv": {
        "sample": ACC, "gene_key": chk("regex", r"[a-z0-9]+"), "called_by": chk("enum", {"RGI", "AMRFinderPlus"}),
        "rgi_name": OPT, "amrfinder_name": OPT, "contig": OPT, "start": INT_O, "end": INT_O},
    "qc_summary.tsv": {
        "sample": ACC, "species": OPT, "species_key": OPT, "tier": OPT,
        "checkm_source": chk("enum", {"reported", "checkm2", "none"}), "completeness": NUM_O, "contamination": NUM_O,
        "n_contigs": INT_O, "n50": INT_O, "length": INT_O, "gc": NUM_O, "n_fraction": NUM_O, "length_ratio": NUM_O,
        "gc_delta": NUM_O, "skani_ani": NUM_O, "skani_af": NUM_O, "skani_ref": OPT, "ani_status": OPT,
        "qc_status": chk("enum", {"pass", "fail"}),
        "fail_reasons": chk("list", {"completeness", "contamination", "contigs", "n50", "length", "gc", "n_fraction",
                                     "skani_species", "ani_failed", "atypical", "species_filter", "no_checkm"},
                            optional=True)},
    "qc_pass.tsv": {"sample": ACC, "species": OPT, "species_key": OPT},
    "amrrules_markers.tsv": {
        "sample": ACC, "drug": S, "drug_class": S, "marker": S, "basis": chk("enum", {"rule non-S", "no rule", "rule S"}),
        "amrfinder_scope": chk("enum", {"core", "plus"}, optional=True), "clinical_category": OPT, "phenotype": OPT,
        "evidence_grade": OPT, "rule_ids": OPT, "combo_rules": OPT, "organism": S},
    "amrrules_coverage.tsv": {"species": OPT, "amrrules_organism": S, "ruleset": S, "n_rules": INT, "n_genomes": INT},
    "card_drugs.tsv": {"drug": S, "aro": OPT, "drug_class": S, "ancestors": OPT, "synonyms": OPT, "components": OPT},
    "spn_pbp_calls.tsv": {"sample": ACC, "antibiotic": chk("enum", {"penicillin", "amoxicillin", "meropenem", "cefotaxime",
                                                                   "ceftriaxone", "cefuroxime"}),
                          "mic": OPT, "context": chk("enum", {"meningitis", "non-meningitis", "single"}), "category": OPT},
    "phenotypes_collapsed.tsv": {
        "sample": ACC, "antibiotic": S,
        "phenotype": chk("enum", {"Resistant", "Intermediate", "Susceptible", "Nonsusceptible", "conflict"}),
        "n_records": INT},
    "candidates.tsv": {
        "accession": ACC, "paired_accession": chk("accession", optional=True), "sources": chk("list", {"ncbi", "bvbrc", "atb"}),
        "organism": OPT, "species": OPT, "taxid": INT_O, "strain": OPT, "biosample": OPT,
        "assembly_level": chk("enum", {"Complete Genome", "Chromosome", "Scaffold", "Contig"}, optional=True),
        "assembly_status": OPT, "release_date": chk("regex", r"\d{4}-\d{2}-\d{2}", optional=True),
        "collection_year": chk("regex", r"\d{4}", optional=True), "n_contigs": INT_O,
        "contig_n50": INT_O, "genome_length": INT_O, "gc_percent": NUM_O, "checkm_completeness": NUM_O,
        "checkm_contamination": NUM_O, "checkm_source": chk("enum", {"ncbi", "bvbrc", "atb"}, optional=True),
        "ani_status": chk("enum", {"OK", "Inconclusive", "Failed"}, optional=True), "atypical": BOOL,
        "atypical_reasons": OPT, "is_mag": BOOL, "bvbrc_genome_id": OPT,
        "bvbrc_genome_quality": OPT, "tier": chk("enum", {"high", "medium_high", "low", "excluded", "unassessed"}),
        "tier_reason": chk("list", None, optional=True), "selected": BOOL,
        "duplicate_of": chk("accession", optional=True),
        "bioproject": chk("regex", r"PRJ[A-Z]{1,2}\d+", optional=True), "sample_project": OPT,
        "sample_project_source": chk("enum", {"biosample", "assembly", "run_study", "owner", "none"}),
        "project_weight": NUM_O},
    # MGE clusters + length bins (run_mge_clusters): mge_clusters/
    "mge_clusters.tsv": {
        "sample": ACC, "element_id": S, "element_class": chk("enum", {"plasmid", "provirus", "virus"}),
        "group": chk("enum", {"plasmid", "virus"}), "length": INT_O, "length_bin": OPT, "cluster": OPT,
        "representative": OPT, "cluster_size": INT_O, "cluster_genomes": INT_O, "conjugative": BOOL, "amr_genes": OPT},
    "mge_cluster_summary.tsv": {
        "cluster": S, "group": chk("enum", {"plasmid", "virus"}), "n_elements": INT, "n_genomes": INT,
        "pct_genomes": NUM_O, "representative": S, "representative_length": INT_O, "length_bin": OPT,
        "median_length": INT_O, "min_length": INT_O, "max_length": INT_O, "element_classes": S, "n_elements_amr": INT,
        "pct_elements_amr": NUM_O, "amr_genes": OPT, "n_conjugative": INT},
    "mge_length_bins.tsv": {
        "element_class": chk("enum", {"plasmid", "provirus", "virus"}), "length_bin": S, "bin_min": INT,
        "bin_max": INT_O, "n_elements": INT, "n_genomes": INT, "pct_genomes": NUM_O, "median_length": INT_O,
        "n_clusters": INT_O, "n_singleton_clusters": INT_O, "n_elements_amr": INT, "pct_elements_amr": NUM_O,
        "top_amr_genes": OPT, "n_conjugative": INT_O},
    # PAN-GWES (run_pangwes): pangwes/<species_key>/<species_key>_k<k>.*
    "pangwes_samples": {"sgg_index": INT, "reference_index": INT, "sample": ACC, "record": S},
    "pangwes_sample_weights": {"sample": ACC, "lineage": OPT, "lineage_size": INT, "weight": chk("num")},
    "pangwes_gwes_pairs": {
        "species": OPT, "unitig1": INT, "unitig2": INT, "mi": chk("num"), "aracne": BOOL, "connected_sgg": INT,
        "connected_frac": NUM_O, "mean_distance": INT, "median_distance": INT_O, "min_distance": INT,
        "max_distance": INT, "rsd": chk("num"), "beyond_ld": BOOL, "unitig1_seq": OPT, "unitig2_seq": OPT},
}


def schema_for(name):
    """(schema key, kind) for a basename: kind is 'fixed', 'presence' or 'class_presence'; None if unknown."""
    if name in ("amrfinder_hits.tsv", "rgi_hits.tsv"):
        return "hits", "fixed"
    if name in ("amrfinder_genome_summary.tsv", "rgi_genome_summary.tsv"):
        return "genome_summary", "fixed"
    if name in ("amrfinder_class_presence.tsv", "rgi_class_presence.tsv"):
        return "class_presence", "class_presence"
    if name in ("amrfinder_presence.tsv", "rgi_presence.tsv"):
        return "presence", "presence"
    if name in SCHEMAS:
        return name, "fixed"
    for suffix in ("samples", "sample_weights", "gwes_pairs"):     # PAN-GWES tables carry the species stem
        if name.endswith(f".{suffix}.tsv"):
            return f"pangwes_{suffix}", "fixed"
    return None


# ----------------------------------------------------------------------------------------------- table checks
def read_raw(path):
    """(header, rows, errors) with format-level checks (encoding, line ends, row width)."""
    errs = []
    with open(path, "rb") as fh:
        data = fh.read()
    if b"\r" in data:
        errs.append("contains \\r (line ends must be \\n)")
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        return [], [], ["not UTF-8"]
    if text and not text.endswith("\n"):
        errs.append("last line lacks a newline")
    lines = text.replace("\r", "").split("\n")
    if lines and lines[-1] == "":
        lines = lines[:-1]
    if not lines:
        return [], [], ["empty file (no header)"]
    header = lines[0].split("\t")
    rows = []
    for i, ln in enumerate(lines[1:], start=2):
        t = ln.split("\t")
        if len(t) != len(header):
            errs.append(f"line {i}: {len(t)} fields, header has {len(header)}")
            continue
        rows.append((i, t))
    if len(set(header)) != len(header):
        errs.append("duplicate column names")
    return header, rows, errs


def generic_cells(header, rows, errs):
    """NA-like cells and stray '-' (allowed only in strand)."""
    for i, t in rows:
        for h, v in zip(header, t):
            if v.strip().lower() in BAD_CELLS and (h, v) not in ENUM_WORDS:
                errs.append(f"line {i} {h}: missing value written as '{v}' (must be empty)")
            elif v == "-" and h != "strand":
                errs.append(f"line {i} {h}: '-' used as a value")
            elif v != v.strip():
                errs.append(f"line {i} {h}: leading/trailing whitespace")


def check_fixed(key, header, rows, errs):
    """Exact header order and per-column validators, plus table-specific rules."""
    spec = SCHEMAS[key] if key in SCHEMAS else {"hits": HIT_COLS, "genome_summary": SUMMARY}[key]
    want = list(spec)
    if header != want:
        missing = [c for c in want if c not in header]
        extra = [c for c in header if c not in want]
        errs.append(f"header mismatch: missing={missing} extra={extra}" if missing or extra
                    else f"column order differs: {header}")
        return
    for i, t in rows:
        r = dict(zip(header, t))
        for c, f in spec.items():
            e = f(r[c])
            if e:
                errs.append(f"line {i} {c}='{r[c]}': {e}")
        extra_rules(key, i, r, errs)


def extra_rules(key, i, r, errs):
    """Cross-column rules from CONTRACT."""
    if key == "hits":
        if r["passes_filter"] == "true" and r["filter_reason"]:
            errs.append(f"line {i}: passing hit has filter_reason '{r['filter_reason']}'")
        if r["passes_filter"] == "false" and not r["filter_reason"]:
            errs.append(f"line {i}: failing hit without filter_reason")
        if r["tool"] == "RGI" and r["evidence"] not in ("Perfect", "Strict", "Loose"):
            errs.append(f"line {i}: RGI evidence '{r['evidence']}' not Perfect/Strict/Loose")
        if r["tool"] == "AMRFinderPlus" and r["evidence"] and not AMR_METHODS.match(r["evidence"]):
            errs.append(f"line {i}: unknown AMRFinderPlus Method '{r['evidence']}'")
        if r["scope"] == "intrinsic" and r["passes_filter"] == "true":
            errs.append(f"line {i}: intrinsic hit passes the filter")
        if r["tool"] == "RGI" and r["scope"] == "plus":
            errs.append(f"line {i}: RGI hit with scope plus")
    if key in ("hits", "amr_locations.tsv", "discordant_calls.tsv", "genomad_elements.tsv"):
        if is_int(r.get("start", "")) and is_int(r.get("end", "")) and int(r["start"]) > int(r["end"]):
            errs.append(f"line {i}: start > end")
        if r.get("start") and is_int(r["start"]) and int(r["start"]) < 1:
            errs.append(f"line {i}: start < 1 (coordinates are 1-based)")
    if key == "genome_summary":
        n = len(r["classes"].split(";")) if r["classes"] else 0
        if is_int(r["n_classes"]) and int(r["n_classes"]) != n:
            errs.append(f"line {i}: n_classes {r['n_classes']} != {n} listed classes")
        ng = len(r["genes"].split(";")) if r["genes"] else 0
        if is_int(r["n_genes"]) and int(r["n_genes"]) != ng:
            errs.append(f"line {i}: n_genes {r['n_genes']} != {ng} listed genes")
    if key == "genomad_elements.tsv":
        if is_int(r["start"]) and is_int(r["end"]) and is_int(r["length"]) and \
                int(r["end"]) - int(r["start"]) + 1 != int(r["length"]):
            errs.append(f"line {i}: length != end - start + 1")
        if r["element_class"] != "provirus" and r["start"] != "1":
            errs.append(f"line {i}: whole-contig element does not start at 1")
    if key == "class_concordance.tsv":
        tot = sum(int(r[c]) for c in ("n_both", "n_rgi_only", "n_amrfinder_only", "n_neither") if is_int(r[c]))
        if is_int(r["n_genomes"]) and tot != int(r["n_genomes"]):
            errs.append(f"line {i}: counts sum {tot} != n_genomes {r['n_genomes']}")


def check_matrix(kind, header, rows, errs):
    """Presence matrices: first column sample, 0/1 values, unique samples; class columns are harmonised labels."""
    if not header or header[0] != "sample":
        errs.append("first column must be 'sample'")
        return
    if kind == "class_presence":
        bad = [c for c in header[1:] if c not in CLASSES]
        if bad:
            errs.append(f"class columns not harmonised labels: {bad}")
    seen = set()
    for i, t in rows:
        if ACCESSION.match(t[0]) is None:
            errs.append(f"line {i}: sample '{t[0]}' is not an accession")
        if t[0] in seen:
            errs.append(f"line {i}: duplicate sample {t[0]}")
        seen.add(t[0])
        bad = [h for h, v in zip(header[1:], t[1:]) if v not in ("0", "1")]
        if bad:
            errs.append(f"line {i}: non 0/1 values in {bad[:3]}")


def check_file(path):
    """Validate one file; returns (schema key, list of errors)."""
    key, kind = schema_for(os.path.basename(path))
    header, rows, errs = read_raw(path)
    if header:
        generic_cells(header, rows, errs)
        if kind == "fixed":
            check_fixed(key, header, rows, errs)
        else:
            check_matrix(kind, header, rows, errs)
    return key, errs, len(rows)


def collect(paths):
    """Known-schema files under the given files/directories."""
    out = []
    for p in paths:
        if os.path.isdir(p):
            for root, _dirs, files in os.walk(p):
                out += [os.path.join(root, f) for f in files if schema_for(f)]
        elif schema_for(os.path.basename(p)):
            out.append(p)
    return sorted(set(out))


def main(argv=None):
    """CLI entry point."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("paths", nargs="+")
    ap.add_argument("--require", default="", help="comma-separated basenames that must be present")
    ap.add_argument("--max-errors", type=int, default=10)
    a = ap.parse_args(argv)
    files, failed = collect(a.paths), 0
    for f in files:
        key, errs, n = check_file(f)
        status = "OK  " if not errs else "FAIL"
        failed += bool(errs)
        print(f"{status} {f}  [{key}; {n} rows]")
        for e in errs[: a.max_errors]:
            print(f"      - {e}")
        if len(errs) > a.max_errors:
            print(f"      ... {len(errs) - a.max_errors} more")
    names = {os.path.basename(f) for f in files}
    for r in [x for x in a.require.split(",") if x]:
        if r not in names:
            print(f"FAIL required table missing: {r}")
            failed += 1
    print(f"checked {len(files)} tables; {failed} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
