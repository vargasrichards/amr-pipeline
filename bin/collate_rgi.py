#!/usr/bin/env python3
"""Collate per-genome RGI (CARD) results into the standardised CONTRACT tables, applying adapted filters.

Inputs
  --per-genome DIR   <sample>.rgi.txt.gz (or .rgi.txt): `rgi main -t contig` tab output.
  --samples FILE     qc/qc_pass.tsv (sample, species, species_key); defines matrix rows and per-genome genus.
  --card-json FILE   card.json of the CARD release used (optional): adds the model organism (NCBI taxonomy of the
                     model sequence) to the genus test for variant models, and its version to the report.
  --version FILE     rgi_version.txt from RGI_MAIN (copied to rgi_version.txt).
  --class-map / --aliases / --intrinsic   assets/drug_class_map.tsv, gene_aliases.tsv, intrinsic_genes.tsv

Outputs (in --outdir)
  rgi_hits.tsv, rgi_presence.tsv, rgi_class_presence.tsv, rgi_genome_summary.tsv, rgi_filter_report.txt,
  rgi_version.txt

Adapted filters (first failing rule is reported in filter_reason):
  loose                Cut_Off == Loose (unless --keep-loose)
  variant_other_genus  protein variant / overexpression / knockout and rRNA models are kept only if the target
                       genus occurs in the CARD model name (Best_Hit_ARO) or in the model organism (card.json).
                       --variant-genus auto = genus of each genome's species; a genus name forces one genus;
                       'none' disables the rule.  Removes e.g. 'Mycobacterium tuberculosis rpoC ...' in pneumococci.
  identity / coverage  protein homolog models only: Best_Identities < --min-identity or
                       Percentage Length of Reference Sequence < --min-coverage (removes low-identity vanY hits)
  intrinsic            Best_Hit_ARO listed in assets/intrinsic_genes.tsv for the species (scope = intrinsic)
RGI multi-class efflux hits (Resistance Mechanism contains 'antibiotic efflux' and >= 3 harmonised classes) are
labelled efflux-multidrug so one pump does not count as multidrug resistance.
"""
import argparse
import collections
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import amrlib as L  # noqa: E402  (bin/amrlib.py)

SUFFIXES = (".rgi.txt.gz", ".rgi.txt")


def parse_args(argv=None):
    """Command-line interface."""
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--per-genome", required=True, help="directory of <sample>.rgi.txt[.gz]")
    p.add_argument("--samples", help="qc_pass.tsv defining the genome set and species")
    p.add_argument("--card-json", help="card.json (model organisms, CARD version)")
    p.add_argument("--version", help="rgi_version.txt to copy")
    p.add_argument("--class-map", required=True)
    p.add_argument("--aliases", required=True)
    p.add_argument("--intrinsic", required=True)
    p.add_argument("--min-identity", type=float, default=90.0)
    p.add_argument("--min-coverage", type=float, default=80.0)
    p.add_argument("--variant-genus", default="auto", help="auto | <Genus> | none")
    p.add_argument("--species", default="", help="species used when --samples lacks one (e.g. params.species)")
    p.add_argument("--keep-loose", action="store_true")
    p.add_argument("--outdir", default=".")
    return p.parse_args(argv)


def model_kind(model_type):
    """RGI Model_type -> CONTRACT mechanism (gene | point | rrna)."""
    m = (model_type or "").lower()
    if "rrna" in m:
        return "rrna"
    if "homolog" in m:
        return "gene"
    return "point"  # protein variant, overexpression and knockout models


def load_card(path):
    """(version, {model_id: set(organism names)}) from card.json; ('', {}) without a file."""
    if not path or not os.path.exists(path):
        return "", {}
    with open(path, encoding="utf-8") as fh:
        j = json.load(fh)
    orgs = {}
    for k, v in j.items():
        if k.startswith("_") or not isinstance(v, dict):
            continue
        names = set()
        for seq in (v.get("model_sequences") or {}).get("sequence", {}).values():
            n = (seq.get("NCBI_taxonomy") or {}).get("NCBI_taxonomy_name")
            if n:
                names.add(n)
        orgs[str(v.get("model_id", k))] = names
    return str(j.get("_version", "")), orgs


def target_genus(species, a):
    """Genus that variant models must match for this genome ('' = no restriction)."""
    g = (a.variant_genus or "").strip()
    if g.lower() == "none" or g == "":
        return ""
    if g.lower() == "auto":
        return L.genus_of(species or a.species)
    return g


def variant_matches(r, genus, card_orgs):
    """True if the target genus is in the variant model's name or organism (no genus -> True)."""
    if not genus:
        return True
    g = genus.lower()
    if g in (r.get("Best_Hit_ARO") or "").lower():
        return True
    return any(n.lower().startswith(g) for n in card_orgs.get((r.get("Model_ID") or "").strip(), ()))


def filter_reason(r, mechanism, genus, intrinsic, card_orgs, a):
    """First failing adapted filter for one RGI row, or '' if it passes."""
    if (r.get("Cut_Off") or "").strip() == "Loose" and not a.keep_loose:
        return "loose"
    if mechanism in ("point", "rrna") and not variant_matches(r, genus, card_orgs):
        return "variant_other_genus"
    if mechanism == "gene":
        ident, cov = L.num(r.get("Best_Identities"), 0.0), L.num(r.get("Percentage Length of Reference Sequence"), 0.0)
        if ident < a.min_identity:
            return "identity"
        if cov < a.min_coverage:
            return "coverage"
    if intrinsic:
        return "intrinsic"
    return ""


def harmonise_classes(r, mapper):
    """Harmonised drug classes of an RGI row (efflux pumps with >= 3 classes -> efflux-multidrug)."""
    cl = mapper.map("RGI", [("class", r.get("Drug Class"), r";"), ("antibiotic", r.get("Antibiotic"), r";"),
                            ("gene", r.get("Best_Hit_ARO"), r"$^")])  # gene: whole name, never split
    if "antibiotic efflux" in (r.get("Resistance Mechanism") or "").lower() and L.mdr_count(cl) >= 3:
        return ["efflux-multidrug"]
    return cl


def standardise(sample, species, r, keyer, mapper, intr, card_orgs, a):
    """One raw RGI row -> one CONTRACT hits row."""
    gene = (r.get("Best_Hit_ARO") or "").strip()
    mechanism = model_kind(r.get("Model_type"))
    is_intr = intr.is_intrinsic(species, "RGI", gene)
    genus = target_genus(species, a)
    reason = filter_reason(r, mechanism, genus, is_intr, card_orgs, a)
    start, end = L.ordered_coords(r.get("Start"), r.get("Stop"))
    return {"sample": sample, "tool": "RGI", "gene": gene, "gene_key": keyer.key("RGI", gene, mechanism),
            "drug_class": ";".join(harmonise_classes(r, mapper)), "tool_class": (r.get("Drug Class") or "").strip(),
            "mechanism": mechanism, "scope": "intrinsic" if is_intr else "core",
            "contig": (r.get("Contig") or "").strip(), "start": start, "end": end,
            "strand": r.get("Orientation"), "identity": r.get("Best_Identities"),
            "coverage": r.get("Percentage Length of Reference Sequence"), "evidence": r.get("Cut_Off"),
            "passes_filter": reason == "", "filter_reason": reason, "_model_type": r.get("Model_type", "")}


def write_report(path, a, card_version, univ, files, hits, n_pass, n_gen, mapper):
    """Human-readable rgi_filter_report.txt: parameters, counts per rule and the genes each rule removed."""
    by_reason = collections.Counter(h["filter_reason"] or "pass" for h in hits)
    genes_by_reason = collections.defaultdict(collections.Counter)
    for h in hits:
        genes_by_reason[h["filter_reason"] or "pass"][h["gene"]] += 1
    L_ = [f"RGI filter report",
          f"CARD version (card.json): {card_version or 'unknown (no --card-json)'}",
          f"parameters: min_identity={a.min_identity} min_coverage={a.min_coverage} "
          f"variant_genus={a.variant_genus} keep_loose={a.keep_loose}",
          f"genomes: {len(univ)}; with RGI result file: {sum(1 for s in univ if s in files)}; "
          f"missing result file: {sum(1 for s in univ if s not in files)}",
          f"raw hits: {len(hits)}; passing: {n_pass} in {n_gen} genomes", "",
          "raw hits by Cut_Off: " + ", ".join(f"{k}={v}" for k, v in
                                              sorted(collections.Counter(h['evidence'] for h in hits).items())),
          "raw hits by Model_type: " + ", ".join(f"{k}={v}" for k, v in
                                                 sorted(collections.Counter(h['_model_type'] for h in hits).items())),
          "", "hits by filter outcome (first failing rule):"]
    for reason in ["pass", "loose", "variant_other_genus", "identity", "coverage", "intrinsic"]:
        L_.append(f"  {reason:<20} {by_reason.get(reason, 0)}")
        for g, n in genes_by_reason[reason].most_common(15):
            L_.append(f"      {n:>7}  {g}")
    if mapper.unknown:
        L_ += ["", "class tokens not in drug_class_map.tsv (mapped to 'other'):"]
        L_ += [f"  {tok} ({n})" for (t, tok), n in sorted(mapper.unknown.items())]
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(L_) + "\n")


def main(argv=None):
    """Read, standardise, filter and write the RGI CONTRACT tables and the filter report."""
    a = parse_args(argv)
    os.makedirs(a.outdir, exist_ok=True)
    keyer, mapper, intr = L.GeneKeyer(a.aliases), L.ClassMapper(a.class_map), L.IntrinsicMatcher(a.intrinsic)
    card_version, card_orgs = load_card(a.card_json)
    samples = L.load_samples(a.samples)
    files = {L.sample_from_path(f, SUFFIXES): f for f in L.list_files(a.per_genome, SUFFIXES)}
    univ = L.universe(samples, files)
    hits = []
    for s in univ:
        if s in files:
            species = samples.get(s) or a.species
            hits += [standardise(s, species, r, keyer, mapper, intr, card_orgs, a) for r in L.read_tsv(files[s])]
    n_pass, n_gen = L.write_hit_outputs(hits, univ, "rgi", a.outdir)
    write_report(os.path.join(a.outdir, "rgi_filter_report.txt"), a, card_version, univ, files, hits, n_pass, n_gen,
                 mapper)
    L.copy_version([a.version], os.path.join(a.outdir, "rgi_version.txt"))
    L.log(f"[collate_rgi] genomes {len(univ)}; hits {len(hits)}, passing {n_pass} in {n_gen} genomes")


if __name__ == "__main__":
    main()
