#!/usr/bin/env python3
"""Collate per-genome geNomad summaries into genomad_elements.tsv and genomad_genome_summary.tsv (CONTRACT genomad/).

Inputs
  --per-genome DIR  one sub-directory per sample, or batch archives (DIR/*.tar) holding them:
                    DIR/<sample>/<sample>_summary/ with
                    <sample>_plasmid_summary.tsv, <sample>_virus_summary.tsv and (written by the GENOMAD process)
                    <sample>_contigs.tsv (contig, length, description).  Without the contigs table, plasmid and
                    virus lengths come from the summaries and `replicon` stays empty.
  --status FILE|DIR genomad_status.tsv files (sample, status, message) from the GENOMAD tasks.
  --samples FILE    qc/qc_pass.tsv; genomes without any geNomad result get status 'failed'.
  --version FILE    genomad_version.txt to copy.

Outputs (in --outdir): genomad_elements.tsv, genomad_genome_summary.tsv, genomad_version.txt

Rules
  element_class  plasmid (plasmid summary), provirus (virus summary topology 'Provirus'), virus (other virus rows).
  start/end      whole-contig elements 1..contig length; proviruses from `coordinates`.
  replicon       label from the contig's FASTA description: 'plasmid <name>' -> <name>, 'chromosome' -> chromosome.
  conjugative    a plasmid whose geNomad conjugation_genes (ConjScan labels) contain a relaxase (MOB*) and at least
                 one mating-pair-formation gene (T_virB*, F_tra*, I_tra*, virb4, ...) -> n_conjugative_plasmids
                 (MOB only = mobilisable, not counted).
"""
import argparse
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import amrlib as L  # noqa: E402  (bin/amrlib.py)

ELEMENT_COLS = ["sample", "element_id", "contig", "element_class", "topology", "start", "end", "length", "score",
                "fdr", "n_genes", "n_hallmarks", "marker_enrichment", "conjugation_genes", "amr_genes", "taxonomy",
                "replicon"]
SUMMARY_COLS = ["sample", "n_plasmid", "n_provirus", "n_virus", "plasmid_bp", "provirus_bp", "virus_bp",
                "n_conjugative_plasmids", "status"]


def parse_args(argv=None):
    """Command-line interface."""
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--per-genome", required=True, help="directory with <sample>/<sample>_summary/")
    p.add_argument("--status", nargs="*", default=[], help="genomad_status.tsv files or directories")
    p.add_argument("--samples", help="qc_pass.tsv defining the genome set")
    p.add_argument("--version", help="genomad_version.txt to copy")
    p.add_argument("--outdir", default=".")
    return p.parse_args(argv)


def find_summaries(directory):
    """{sample: {file name: readable path}} for DIR/<sample>/<prefix>_summary/ (prefix normally == sample) or
    DIR/<sample>_summary/, in folders or in batch archives (amrlib.list_tree).  The first summary folder of a
    sample (sorted) is used."""
    found = {}
    for rel, path in L.list_tree(directory):
        parts = rel.split("/")
        if len(parts) == 3 and parts[1].endswith("_summary"):
            sample, sdir = parts[0], parts[1]
        elif len(parts) == 2 and parts[0].endswith("_summary"):
            sample, sdir = parts[0][: -len("_summary")], parts[0]
        else:
            continue
        found.setdefault(sample, {}).setdefault(sdir, {})[parts[-1]] = path
    return {s: d[sorted(d)[0]] for s, d in found.items()}


def summary_file(sdir, kind):
    """Path of <prefix>_<kind>.tsv in a summary folder listing ({file name: path}; None if absent)."""
    for f in sorted(sdir):
        if f.endswith(f"_{kind}.tsv") or f.endswith(f"_{kind}.tsv.gz"):
            return sdir[f]
    return None


def replicon_label(description):
    """Replicon label from a FASTA description ('... plasmid pBK13048-KPC14, complete sequence' -> pBK13048-KPC14)."""
    d = description or ""
    m = re.search(r"\bplasmid\s+([^\s,;]+)", d, re.I)
    if m and m.group(1).lower() not in ("sequence", "complete"):
        return m.group(1)
    if re.search(r"\bplasmid\b", d, re.I):
        return "plasmid"
    if re.search(r"\bchromosome\b|complete genome", d, re.I):
        return "chromosome"
    return ""


def as_list(v):
    """geNomad multi-value cell -> ';'-list without spaces ('' for NA)."""
    s = L.clean(v)
    return ";".join(x.strip() for x in re.split(r"[;,]", s) if x.strip()) if s else ""


def is_conjugative(conj_genes):
    """Relaxase (ConjScan MOB*) plus >= 1 mating-pair-formation gene (T_virB*, F_tra*, I_tra*, virb4, traU ...)."""
    g = [x.lower() for x in conj_genes.split(";") if x]
    has_mob = any(x.startswith("mob") for x in g)
    has_mpf = any(not x.startswith("mob") for x in g)
    return has_mob and has_mpf


def elements_for(sample, sdir):
    """Element rows for one sample's summary folder ({file name: path}, find_summaries)."""
    contigs = {}
    cf = summary_file(sdir, "contigs")
    if cf:
        contigs = {r["contig"]: r for r in L.read_tsv(cf)}
    rows = []
    pf = summary_file(sdir, "plasmid_summary")
    for r in (L.read_tsv(pf) if pf else []):
        c = r["seq_name"]
        clen = L.num(contigs.get(c, {}).get("length")) or L.num(r.get("length"))
        rows.append({"sample": sample, "element_id": c, "contig": c, "element_class": "plasmid",
                     "topology": r.get("topology"), "start": 1, "end": int(clen) if clen else "",
                     "length": int(clen) if clen else r.get("length"), "score": r.get("plasmid_score"),
                     "fdr": r.get("fdr"), "n_genes": r.get("n_genes"), "n_hallmarks": r.get("n_hallmarks"),
                     "marker_enrichment": r.get("marker_enrichment"),
                     "conjugation_genes": as_list(r.get("conjugation_genes")), "amr_genes": as_list(r.get("amr_genes")),
                     "taxonomy": "", "replicon": replicon_label(contigs.get(c, {}).get("description"))})
    vf = summary_file(sdir, "virus_summary")
    for r in (L.read_tsv(vf) if vf else []):
        sid = r["seq_name"]
        provirus = (r.get("topology") or "").lower() == "provirus"
        contig = re.sub(r"\|provirus.*$", "", sid)
        if provirus:
            m = re.match(r"^\s*(\d+)\s*-\s*(\d+)\s*$", r.get("coordinates") or "")
            start, end = (int(m.group(1)), int(m.group(2))) if m else (None, None)
            if start is None:  # fall back to the seq_name suffix contig|provirus_<start>_<end>
                m = re.search(r"\|provirus_(\d+)_(\d+)$", sid)
                start, end = (int(m.group(1)), int(m.group(2))) if m else ("", "")
        else:
            clen = L.num(contigs.get(contig, {}).get("length")) or L.num(r.get("length"))
            start, end = 1, int(clen) if clen else ""
        length = (end - start + 1) if isinstance(start, int) and isinstance(end, int) else r.get("length")
        rows.append({"sample": sample, "element_id": sid, "contig": contig,
                     "element_class": "provirus" if provirus else "virus", "topology": r.get("topology"),
                     "start": start, "end": end, "length": length, "score": r.get("virus_score"), "fdr": r.get("fdr"),
                     "n_genes": r.get("n_genes"), "n_hallmarks": r.get("n_hallmarks"),
                     "marker_enrichment": r.get("marker_enrichment"), "conjugation_genes": "", "amr_genes": "",
                     "taxonomy": as_list(r.get("taxonomy")),
                     "replicon": replicon_label(contigs.get(contig, {}).get("description"))})
    return rows


def read_status(paths):
    """{sample: status} from genomad_status.tsv files/directories."""
    files = []
    for p in paths:
        files += L.list_files(p, (".tsv",)) if os.path.isdir(p) else [p]
    st = {}
    for f in files:
        for r in L.read_tsv(f):
            if r.get("sample"):
                st[r["sample"]] = "ok" if r.get("status") == "ok" else "failed"
    return st


def genome_summary(sample, els, status):
    """One genomad_genome_summary row."""
    def bp(cls):
        return sum(int(L.num(e["length"], 0)) for e in els if e["element_class"] == cls)
    pls = [e for e in els if e["element_class"] == "plasmid"]
    return {"sample": sample, "n_plasmid": len(pls),
            "n_provirus": sum(e["element_class"] == "provirus" for e in els),
            "n_virus": sum(e["element_class"] == "virus" for e in els),
            "plasmid_bp": bp("plasmid"), "provirus_bp": bp("provirus"), "virus_bp": bp("virus"),
            "n_conjugative_plasmids": sum(is_conjugative(e["conjugation_genes"]) for e in pls), "status": status}


def main(argv=None):
    """Read all summaries and write the two geNomad CONTRACT tables."""
    a = parse_args(argv)
    os.makedirs(a.outdir, exist_ok=True)
    found, status = find_summaries(a.per_genome), read_status(a.status)
    samples = L.load_samples(a.samples)
    univ = L.universe(samples, set(found) | set(status))
    elements, summary = [], []
    for s in univ:
        st = status.get(s, "ok" if s in found else "failed")
        if st == "ok" and s not in found:
            st = "failed"
        els = elements_for(s, found[s]) if st == "ok" else []
        elements += els
        summary.append(genome_summary(s, els, st))
    L.write_tsv(os.path.join(a.outdir, "genomad_elements.tsv"), ELEMENT_COLS, elements)
    L.write_tsv(os.path.join(a.outdir, "genomad_genome_summary.tsv"), SUMMARY_COLS, summary)
    L.copy_version([a.version], os.path.join(a.outdir, "genomad_version.txt"))
    nf = sum(r["status"] == "failed" for r in summary)
    L.log(f"[collate_genomad] genomes {len(univ)} (failed/missing {nf}); elements {len(elements)}")


if __name__ == "__main__":
    main()
