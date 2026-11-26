#!/usr/bin/env python3
"""
qc_summary.py - species-aware genome QC calls for a mixed collection of bacterial assemblies.

Inputs : CheckM2 quality_report.tsv files, seqkit `stats -a -T` tables, genome_manifest.tsv,
         optional metadata.tsv from `fetch_genomes.py metadata` (for the NCBI ANI taxonomy check).
Checks : (all thresholds are CLI options)
  completeness >= --min-completeness            (CheckM2; species-agnostic)
  contamination <= --max-contamination          (CheckM2; species-agnostic)
  contigs <= --max-contigs, N50 >= --min-n50
  total length within median*(1 +/- --length-tolerance) of the genome's OWN species
      (only for species with >= --min-species-n genomes; otherwise not assessed, recorded as such)
  NCBI ANI taxonomy check != Failed               (if metadata given and --fail-ani-mismatch)
  species matches --include-species / not --exclude-species (regex on the species name)
Species = binomial taken from the NCBI organism name in the manifest.
Outputs: qc_summary.tsv, qc_pass.tsv (sample, species, species_key), species_summary.tsv, qc_report.txt
"""
import argparse, csv, os, re, statistics, sys
from collections import Counter, defaultdict

def norm_name(x):
    b = os.path.basename(x.strip())
    for ext in (".gz", ".fna", ".fasta", ".fas", ".fa"):
        if b.endswith(ext):
            b = b[: -len(ext)]
    return b

def species_of(org):
    t = (org or "").replace("[", "").replace("]", "").split()
    pre = ""
    if t and t[0] == "Candidatus":
        pre, t = "Candidatus ", t[1:]
    if not t:
        return ""
    if len(t) == 1:
        return pre + t[0]
    if t[1] in ("sp.", "sp"):
        return pre + t[0] + " sp."
    return pre + t[0] + " " + t[1]

def species_key(sp):
    return re.sub(r"[^A-Za-z0-9]+", "_", sp).strip("_") or "unknown"

def fnum(x):
    try:
        return float(str(x).replace(",", ""))
    except (TypeError, ValueError):
        return None

def read_tsv(p):
    with open(p, newline="") as fh:
        return [{k.strip(): (v or "").strip() for k, v in r.items()} for r in csv.DictReader(fh, delimiter="\t")]

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--checkm2", nargs="+", required=True)
    ap.add_argument("--seqkit", nargs="+", required=True)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--metadata")
    ap.add_argument("--min-completeness", type=float, default=90)
    ap.add_argument("--max-contamination", type=float, default=5)
    ap.add_argument("--max-contigs", type=int, default=500)
    ap.add_argument("--min-n50", type=float, default=0)
    ap.add_argument("--length-tolerance", type=float, default=0.25)
    ap.add_argument("--min-species-n", type=int, default=10)
    ap.add_argument("--include-species", default="")
    ap.add_argument("--exclude-species", default="")
    ap.add_argument("--fail-ani-mismatch", action="store_true")
    a = ap.parse_args()

    ck = {}
    for f in a.checkm2:
        for r in read_tsv(f):
            ck[norm_name(r["Name"])] = r
    sk = {}
    for f in a.seqkit:
        for r in read_tsv(f):
            sk[norm_name(r["file"])] = r
    man = [r for r in read_tsv(a.manifest) if r.get("fna_path")]
    ani = {}
    if a.metadata and os.path.exists(a.metadata):
        for r in read_tsv(a.metadata):
            ani[r.get("requested", "")] = (r.get("ncbi_ani_status", ""), r.get("ncbi_ani_best_match_organism", ""))

    recs = []
    for m in man:
        s = m["requested"]
        sp = species_of(m.get("organism", ""))
        c, q = ck.get(s, {}), sk.get(s, {})
        recs.append(dict(sample=s, organism=m.get("organism", ""), species=sp, species_key=species_key(sp),
                         source=m.get("source", ""), assembly_level=m.get("assembly_level", ""),
                         completeness=fnum(c.get("Completeness")), contamination=fnum(c.get("Contamination")),
                         checkm2_model=c.get("Completeness_Model_Used", ""),
                         n_contigs=fnum(q.get("num_seqs")), total_length=fnum(q.get("sum_len")),
                         n50=fnum(q.get("N50")), gc=fnum(q.get("GC(%)")),
                         ani_status=ani.get(s, ("", ""))[0], ani_best_match=ani.get(s, ("", ""))[1]))

    lens = defaultdict(list)
    for r in recs:
        if r["total_length"]:
            lens[r["species_key"]].append(r["total_length"])
    med = {k: statistics.median(v) for k, v in lens.items() if len(v) >= a.min_species_n}

    inc = re.compile(a.include_species) if a.include_species else None
    exc = re.compile(a.exclude_species) if a.exclude_species else None
    reasons = Counter()
    for r in recs:
        why = []
        if r["completeness"] is None or r["contamination"] is None:
            why.append("no_checkm2")
        else:
            if r["completeness"] < a.min_completeness: why.append(f"completeness<{a.min_completeness:g}")
            if r["contamination"] > a.max_contamination: why.append(f"contamination>{a.max_contamination:g}")
        if r["n_contigs"] is None:
            why.append("no_seqkit")
        else:
            if r["n_contigs"] > a.max_contigs: why.append(f"contigs>{a.max_contigs}")
            if a.min_n50 and (r["n50"] or 0) < a.min_n50: why.append(f"N50<{a.min_n50:g}")
        m = med.get(r["species_key"])
        r["species_median_length"] = m
        if m and r["total_length"]:
            lo, hi = m * (1 - a.length_tolerance), m * (1 + a.length_tolerance)
            r["length_check"] = "ok" if lo <= r["total_length"] <= hi else "outlier"
            if r["length_check"] == "outlier": why.append("length_outlier_for_species")
        else:
            r["length_check"] = f"not_assessed(n<{a.min_species_n})"
        if a.fail_ani_mismatch and r["ani_status"].lower().startswith("fail"):
            why.append("ncbi_ani_failed")
        if not r["species"]:
            why.append("no_species")
        if inc and not inc.search(r["species"]): why.append("species_not_included")
        if exc and exc.search(r["species"]): why.append("species_excluded")
        r["qc_pass"] = "PASS" if not why else "FAIL"
        r["fail_reasons"] = ";".join(why)
        for w_ in why:
            reasons[w_] += 1

    cols = ["sample", "species", "species_key", "organism", "source", "assembly_level", "completeness", "contamination",
            "checkm2_model", "n_contigs", "total_length", "n50", "gc", "species_median_length", "length_check",
            "ani_status", "ani_best_match", "qc_pass", "fail_reasons"]
    recs.sort(key=lambda r: r["sample"])
    with open("qc_summary.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in recs:
            w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in cols})
    with open("qc_pass.tsv", "w") as fh:
        fh.write("sample\tspecies\tspecies_key\n")
        for r in recs:
            if r["qc_pass"] == "PASS":
                fh.write(f"{r['sample']}\t{r['species']}\t{r['species_key']}\n")
    by = defaultdict(lambda: [0, 0])
    for r in recs:
        by[(r["species"], r["species_key"])][0] += 1
        by[(r["species"], r["species_key"])][1] += r["qc_pass"] == "PASS"
    with open("species_summary.tsv", "w") as fh:
        fh.write("species\tspecies_key\tn_genomes\tn_pass\tmedian_length\tlength_check_applied\n")
        for (sp, k), (n, p) in sorted(by.items(), key=lambda x: -x[1][0]):
            fh.write(f"{sp}\t{k}\t{n}\t{p}\t{med.get(k, '')}\t{'yes' if k in med else 'no'}\n")
    npass = sum(r["qc_pass"] == "PASS" for r in recs)
    rep = [f"genomes assessed\t{len(recs)}", f"pass\t{npass}", f"fail\t{len(recs) - npass}",
           f"species\t{len(by)}", f"species with length check (n>={a.min_species_n})\t{len(med)}", "", "fail reasons (a genome can have several):"]
    rep += [f"  {k}\t{v}" for k, v in reasons.most_common()]
    open("qc_report.txt", "w").write("\n".join(rep) + "\n")
    print("\n".join(rep))
    if npass == 0:
        sys.exit("[qc] no genome passed QC - check thresholds / inputs")

if __name__ == "__main__":
    main()
