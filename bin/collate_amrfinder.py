#!/usr/bin/env python3
"""Collate per-genome AMRFinderPlus results into the standardised CONTRACT tables.

Inputs
  --per-genome DIR    <sample>.amrfinder.tsv[.gz] (amrfinder --name <sample> [--plus] output; header-only = no hits).
                      AMRFinderPlus v4 column names and the v3 names (Gene symbol, Element type ...) are accepted.
  --samples FILE      qc/qc_pass.tsv (sample, species, species_key): rows of every matrix and species for the
                      intrinsic-gene lookup.  Without it the genome set is the set of result files.
  --organism DIR|FILE organism_used.tsv file(s) written by AMRFINDER_ORGANISM (merged into one table).
  --version FILE      amrfinder_version.txt from the run (copied).
  --class-map / --aliases / --intrinsic   assets/drug_class_map.tsv, gene_aliases.tsv, intrinsic_genes.tsv

Outputs (in --outdir)
  amrfinder_hits.tsv, amrfinder_presence.tsv, amrfinder_class_presence.tsv, amrfinder_genome_summary.tsv,
  organism_used.tsv (sample, species, organism), amrfinder_version.txt

Filters (first failing rule is reported in filter_reason):
  not_amr_type    Type is not AMR (STRESS / VIRULENCE rows reported by --plus)
  partial_method  Method (without its X/P/N suffix) in --exclude-methods (default PARTIAL INTERNAL_STOP;
                  PARTIAL_CONTIG_END is kept because genes broken at draft-contig ends are usually real)
  identity / coverage   below --min-identity / --min-coverage (default 0: AMRFinderPlus curated cut-offs apply)
  intrinsic       species with an AMRrules ruleset (--amrrules-coverage): every AMRrules rule the call matched says
                  gene context 'core' and phenotype 'wildtype' (--amrrules-interpreted); other species: gene listed
                  in assets/intrinsic_genes.tsv for the genome's species  (scope = intrinsic)
  plus_scope      Scope 'plus' (unless --keep-plus)
"""
import argparse
import os
import sys
import re

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import amrlib as L  # noqa: E402  (bin/amrlib.py)

SUFFIXES = (".amrfinder.tsv.gz", ".amrfinder.tsv")
RENAME = {"Gene symbol": "Element symbol", "Sequence name": "Element name", "Element type": "Type",
          "Element subtype": "Subtype", "% Coverage of reference sequence": "% Coverage of reference",
          "% Identity to reference sequence": "% Identity to reference"}


def parse_args(argv=None):
    """Command-line interface."""
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--per-genome", required=True, help="directory of <sample>.amrfinder.tsv[.gz]")
    p.add_argument("--samples", help="qc_pass.tsv defining the genome set and species")
    p.add_argument("--organism", nargs="*", default=[], help="organism_used.tsv files or directories")
    p.add_argument("--version", help="amrfinder_version.txt to copy")
    p.add_argument("--class-map", required=True)
    p.add_argument("--aliases", required=True)
    p.add_argument("--intrinsic", required=True)
    p.add_argument("--exclude-methods", nargs="*", default=["PARTIAL", "INTERNAL_STOP"])
    p.add_argument("--min-identity", type=float, default=0.0)
    p.add_argument("--min-coverage", type=float, default=0.0)
    p.add_argument("--keep-plus", action="store_true", help="let non-intrinsic 'plus' scope AMR hits pass")
    p.add_argument("--amrrules-interpreted", help="amrrules_interpreted.tsv (modules/amrrules.nf)")
    p.add_argument("--amrrules-coverage", help="amrrules_coverage.tsv: species with an AMRrules ruleset")
    p.add_argument("--outdir", default=".")
    return p.parse_args(argv)


def hit_key(sample, r):
    """Key joining an AMRFinderPlus row to its AMRrules-interpreted copies."""
    return (sample, (r.get("Element symbol") or "").strip(), (r.get("Contig id") or "").strip(),
            (r.get("Start") or "").strip(), (r.get("Stop") or "").strip())


class AMRrulesIntrinsic:
    """What the AMRrules rules say about each call, for species that have a ruleset (assets/intrinsic_genes.tsv is
    then not used for AMRFinderPlus). A hit is intrinsic when it matched at least one rule and every matched rule
    says gene context 'core' and phenotype 'wildtype' (expected in every wild-type genome of the species); it
    confers no resistance when it matched at least one rule and every matched rule (one per drug) says clinical
    category 'S'. Both need every matched rule to agree, so a call that an expert rule makes I or R for any drug
    is neither."""

    def __init__(self, interpreted=None, coverage=None):
        self.species, self.rules = set(), {}
        if coverage and os.path.exists(coverage):
            for r in L.read_tsv(coverage):
                if (r.get("ruleset") or "none") != "none":
                    self.species.add(r["species"])
        if interpreted and os.path.exists(interpreted):
            for r in L.read_tsv(interpreted):
                rid = (r.get("ruleID") or "-").strip()
                if rid in ("", "-"):
                    continue
                self.rules.setdefault(hit_key(r.get("Name", ""), r), []).append(
                    ((r.get("gene context") or "").strip(), (r.get("phenotype") or "").strip(),
                     (r.get("clinical category") or "").strip()))

    def covers(self, species):
        return species in self.species

    def is_intrinsic(self, sample, r):
        m = self.rules.get(hit_key(sample, r), [])
        return bool(m) and all(ctx == "core" and ph == "wildtype" for ctx, ph, _ in m)

    def no_resistance(self, sample, r):
        """True when every AMRrules rule the call matched says clinical category S (susceptible)."""
        m = self.rules.get(hit_key(sample, r), [])
        return bool(m) and all(cat == "S" for _, _, cat in m)


def method_base(method):
    """AMRFinderPlus Method without its X/P/N suffix ('PARTIAL_CONTIG_ENDX' -> 'PARTIAL_CONTIG_END')."""
    m = (method or "").strip()
    if m in METHODS:
        return m
    return m[:-1] if m[-1:] in ("X", "P", "N") and m[:-1] in METHODS else m


METHODS = {"ALLELE", "EXACT", "BLAST", "PARTIAL", "PARTIAL_CONTIG_END", "POINT", "POINT_DISRUPT", "HMM",
           "INTERNAL_STOP"}


def filter_reason(r, mechanism, intrinsic, a):
    """First failing filter for one standardised hit, or '' if it passes."""
    if (r.get("Type") or "").strip() != "AMR":
        return "not_amr_type"
    if method_base(r.get("Method")) in set(a.exclude_methods):
        return "partial_method"
    ident, cov = L.num(r.get("% Identity to reference")), L.num(r.get("% Coverage of reference"))
    if ident is not None and ident < a.min_identity:
        return "identity"
    if cov is not None and cov < a.min_coverage:
        return "coverage"
    if intrinsic:
        return "intrinsic"
    if (r.get("Scope") or "").strip().lower() == "plus" and not a.keep_plus:
        return "plus_scope"
    return ""


def standardise(sample, species, r, keyer, mapper, intr, a, ar=None):
    """One raw AMRFinderPlus row -> one CONTRACT hits row. `ar` (AMRrulesIntrinsic) decides intrinsic calls, and
    which calls an expert rule says confer no resistance, for species with an AMRrules ruleset;
    assets/intrinsic_genes.tsv is used for the other species."""
    sym = (r.get("Element symbol") or "").strip()
    subtype = (r.get("Subtype") or "").strip()
    mechanism = "point" if subtype.upper().startswith("POINT") else "gene"
    no_res = False
    if ar is not None and ar.covers(species):
        is_intr = ar.is_intrinsic(sample, r)
        no_res = ar.no_resistance(sample, r)
    else:
        is_intr = intr.is_intrinsic(species, "AMRFinderPlus", sym) or (
            mechanism == "point" and intr.is_intrinsic(species, "AMRFinderPlus", L.strip_point_suffix(sym)))
    scope = "intrinsic" if is_intr else ("plus" if (r.get("Scope") or "").strip().lower() == "plus" else "core")
    classes = mapper.map("AMRFinderPlus", [("class", r.get("Class"), r"/"), ("subclass", r.get("Subclass"), r"/")]) \
        if (r.get("Type") or "").strip() == "AMR" else []
    reason = filter_reason(r, mechanism, is_intr, a)
    start, end = L.ordered_coords(r.get("Start"), r.get("Stop"))
    cls, sub = L.clean(r.get("Class")), L.clean(r.get("Subclass"))
    tool_class = f"{cls}|{sub}" if sub and sub != cls else cls   # raw AMRFinderPlus Class|Subclass
    return {"sample": sample, "tool": "AMRFinderPlus", "gene": sym,
            "gene_key": keyer.key("AMRFinderPlus", sym, mechanism), "drug_class": ";".join(classes),
            "tool_class": tool_class, "mechanism": mechanism, "scope": scope,
            "contig": (r.get("Contig id") or "").split()[0] if L.clean(r.get("Contig id")) else "",
            "start": start, "end": end, "strand": r.get("Strand"),
            "identity": r.get("% Identity to reference"), "coverage": r.get("% Coverage of reference"),
            "evidence": r.get("Method"), "passes_filter": reason == "", "filter_reason": reason,
            # not a CONTRACT column: amrlib.write_hit_outputs keeps such a call out of the multidrug_3plus count
            "no_resistance": no_res}


def merge_organism(paths, outpath):
    """Concatenate organism_used.tsv files (with or without header) into sample, species, organism."""
    files = []
    for p in paths:
        files += L.list_files(p, (".tsv",)) if os.path.isdir(p) else [p]
    rows = {}
    for f in files:
        with L.open_text(f) as fh:
            for ln in fh:
                t = ln.rstrip("\r\n").split("\t")
                if len(t) >= 3 and t[0] != "sample":
                    rows[t[0]] = {"sample": t[0], "species": t[1], "organism": "" if t[2] == "none" else t[2]}
    L.write_tsv(outpath, ["sample", "species", "organism"], [rows[k] for k in sorted(rows)])
    return rows


def main(argv=None):
    """Read, standardise, filter and write the AMRFinderPlus CONTRACT tables."""
    a = parse_args(argv)
    os.makedirs(a.outdir, exist_ok=True)
    keyer, mapper, intr = L.GeneKeyer(a.aliases), L.ClassMapper(a.class_map), L.IntrinsicMatcher(a.intrinsic)
    ar = AMRrulesIntrinsic(a.amrrules_interpreted, a.amrrules_coverage) if a.amrrules_interpreted else None
    samples = L.load_samples(a.samples)
    org = merge_organism(a.organism, os.path.join(a.outdir, "organism_used.tsv"))
    files = {L.sample_from_path(f, SUFFIXES): f for f in L.list_files(a.per_genome, SUFFIXES)}
    univ = L.universe(samples, files)
    hits = []
    for s in univ:
        if s not in files:
            continue
        species = samples.get(s) or org.get(s, {}).get("species", "")
        for r in L.read_tsv(files[s]):
            r = {RENAME.get(k, k): v for k, v in r.items()}
            hits.append(standardise(s, species, r, keyer, mapper, intr, a, ar))
    missing = [s for s in univ if s not in files]
    n_pass, n_gen = L.write_hit_outputs(hits, univ, "amrfinder", a.outdir)
    L.copy_version([a.version], os.path.join(a.outdir, "amrfinder_version.txt"))
    L.log(f"[collate_amrfinder] genomes {len(univ)} (no result file: {len(missing)}{' e.g. ' + ','.join(missing[:3]) if missing else ''}); "
          f"hits {len(hits)}, passing {n_pass} in {n_gen} genomes")
    for (tool, tok), n in sorted(mapper.unknown.items()):
        L.log(f"[warn] unmapped {tool} class token '{tok}' ({n} hits) -> other; add it to drug_class_map.tsv")


if __name__ == "__main__":
    main()
