#!/usr/bin/env python3
"""Interpret AMRFinderPlus calls with AMRrules (pinned copy from provision_amrrules.py) for every genome.

Inputs
  --pkg DIR          provision_amrrules.py output (amrrules/ package + provenance.tsv)
  --per-genome DIR   <sample>.amrfinder.tsv files, run with --name and --print_node
  --organism PATH    organism_used.tsv file(s)/dir(s) from AMRFINDER_ORGANISM (sample, species, organism)
Outputs (--outdir)
  amrrules_interpreted.tsv     AMRFinderPlus rows + AMRrules annotation (one row per hit x matched rule/drug)
  amrrules_genome_summary.tsv  per sample x CARD drug / drug class: clinical category, phenotype, evidence grade,
                               markers (non-S), markers (no rule), markers (S), ruleIDs, combo rules, organism
  amrrules_coverage.tsv        species, amrrules_organism, ruleset, n_rules, n_genomes
  card_drugs.tsv             CARD drug vocabulary used to match laboratory antibiotics: drug, aro, drug_class
                               (AMRrules' own map), ancestors (all is_a ancestors), synonyms, components (has_part)
  amrrules_version.txt

Species without an AMRrules ruleset are interpreted with an empty ruleset: AMRrules still maps every call to CARD
drugs/classes (from AMRFinderPlus Subclass) and lists it under 'markers (no rule)'. No rule is invented.
The engine itself runs unchanged (python -m amrrules, --no-rule-interpretation none, --annot-opts full).
"""
import argparse
import csv
import glob
import os
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import amrlib as L  # noqa: E402  (bin/amrlib.py: batch archives)

csv.field_size_limit(sys.maxsize)
NO_RULESET_VARIATION = "placeholder: no AMRrules ruleset for this organism (never matches)"


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pkg", required=True)
    p.add_argument("--per-genome", required=True)
    p.add_argument("--organism", nargs="+", required=True)
    p.add_argument("--outdir", default=".")
    p.add_argument("--python", default=sys.executable)
    p.add_argument("--chunk-size", type=int, default=1000,
                   help="genomes per AMRrules engine run (bounds memory; 0 = all at once)")
    return p.parse_args(argv)


def read_organisms(paths):
    """sample -> species from organism_used.tsv files (with or without header)."""
    files = []
    for p in paths:
        files += sorted(glob.glob(os.path.join(p, "*.tsv"))) if os.path.isdir(p) else [p]
    out = {}
    for f in files:
        with open(f) as fh:
            for ln in fh:
                t = ln.rstrip("\r\n").split("\t")
                if len(t) >= 2 and t[0] != "sample" and t[1]:
                    out[t[0]] = t[1]
    return out


def amrrules_organism(species, key):
    """AMRrules organism name for a species: s__<species>, else g__<genus>; None if no ruleset."""
    sp = " ".join(species.split()[:2])
    for cand in (f"s__{sp}", f"g__{sp.split()[0]}" if sp else ""):
        if cand in key:
            return cand
    return None


def concat_inputs(per_genome, out):
    """Concatenate per-genome AMRFinderPlus tables (header once); return the samples with a file.
    The tables are files in `per_genome` or members of the AMRFINDER_ORGANISM batch archives there (amrlib)."""
    files = L.list_files(per_genome, (".amrfinder.tsv",))
    header, samples = None, []
    with open(out, "w") as w:
        for f in files:
            with L.open_text(f) as fh:
                h = fh.readline()
                if not h:
                    continue
                if header is None:
                    if "Hierarchy node" not in h.rstrip("\r\n").split("\t"):
                        sys.exit(f"[run_amrrules] {f} has no 'Hierarchy node' column: run AMRFinderPlus with --print_node")
                    if h.split("\t")[0] != "Name":
                        sys.exit(f"[run_amrrules] {f}: first column is not 'Name' (run AMRFinderPlus with --name)")
                    header = h
                    w.write(h)
                elif h != header:
                    sys.exit(f"[run_amrrules] {f}: header differs from the first file (mixed AMRFinderPlus versions?)")
                w.writelines(fh)
            samples.append(L.sample_from_path(f, (".amrfinder.tsv",)))
    return header, samples


def parse_obo(path):
    """Minimal OBO reader: id -> {name, is_a[], has_part[], synonyms[]} (stdlib only)."""
    terms, cur = {}, None
    with open(path) as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if ln.startswith("["):
                cur = {} if ln == "[Term]" else None
                continue
            if cur is None:
                continue
            if not ln:
                if "id" in cur:
                    terms[cur["id"]] = cur
                cur = None
                continue
            k, _, v = ln.partition(": ")
            if k in ("id", "name"):
                cur[k] = v
            elif k == "is_a":
                cur.setdefault("is_a", []).append(v.split(" ! ")[0].strip())
            elif k == "relationship" and v.startswith("has_part "):
                cur.setdefault("has_part", []).append(v.split()[1])
            elif k == "synonym" and " EXACT " in v and v.startswith('"'):
                cur.setdefault("synonyms", []).append(v.split('"')[1])
    if cur and "id" in cur:
        terms[cur["id"]] = cur
    return terms


def card_drug_table(res_dir, drug_class_map, out):
    """Write card_drugs.tsv for every drug in AMRrules' CARD drug->class map."""
    terms = parse_obo(os.path.join(res_dir, "aro.obo"))
    by_name = {t["name"]: tid for tid, t in terms.items() if "name" in t}
    name = lambda tid: terms.get(tid, {}).get("name", "")  # noqa: E731

    def ancestors(tid):
        seen, stack = [], list(terms.get(tid, {}).get("is_a", []))
        while stack:
            x = stack.pop(0)
            if x not in seen:
                seen.append(x)
                stack += terms.get(x, {}).get("is_a", [])
        return [name(x) for x in seen if name(x)]

    rows = []
    for drug, dclass in sorted(drug_class_map.items()):
        tid = by_name.get(drug, "")
        t = terms.get(tid, {})
        rows.append({"drug": drug, "aro": tid, "drug_class": dclass, "ancestors": ";".join(ancestors(tid)),
                     "synonyms": ";".join(t.get("synonyms", [])),
                     "components": ";".join(name(x) for x in t.get("has_part", []))})
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return len(rows)


def marker_label(r):
    """AMRrules marker label of an interpreted row, as the engine builds it (gene, gene:mutation, gene:-)."""
    gene, mut = (r.get("gene") or "-").strip(), (r.get("mutation") or "-").strip()
    vt = (r.get("variation type") or "").strip()
    if vt == "Gene presence detected":
        return gene
    if vt == "Inactivating mutation detected" or (r.get("Subtype") or "") == "POINT_DISRUPT" or mut in ("", "-"):
        return f"{gene}:-"
    return f"{gene}:{mut}"


def write_markers(interpreted, summary, out):
    """Long table of the AMRrules genome summary: one row per sample x drug/class x marker, with the marker's
    AMRrules basis (rule non-S / rule S / no rule) and the AMRFinderPlus Scope of the call (core / plus).
    Values are copied from the AMRrules outputs; nothing is re-interpreted."""
    scope = {}
    with open(interpreted, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            k = (r.get("Name", ""), marker_label(r))
            sc = (r.get("Scope") or "").strip().lower()
            if sc and scope.get(k) != "core":     # a label seen as core anywhere in the genome stays core
                scope[k] = sc
    cols = ["sample", "drug", "drug_class", "marker", "basis", "amrfinder_scope", "clinical_category",
            "phenotype", "evidence_grade", "rule_ids", "combo_rules", "organism"]
    n, unmatched, seen = 0, 0, set()
    with open(summary, newline="") as fh, open(out, "w", newline="") as fo:
        w = csv.writer(fo, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in csv.DictReader(fh, delimiter="\t"):
            for basis, col in (("rule non-S", "markers (non-S)"), ("no rule", "markers (no rule)"), ("rule S", "markers (S)")):
                for m in (r.get(col) or "-").split(";"):
                    m = m.strip()
                    k = (r["sample"], r["drug"], r["drug class"], m, basis)
                    if not m or m == "-" or k in seen:
                        continue
                    seen.add(k)
                    if r["drug"].strip() in ("", "-") and r["drug class"].strip() in ("", "-"):
                        continue   # AMRrules 'partial hits' row: no drug or class (calls it could not map)
                    sc = scope.get((r["sample"], m.replace(" (core)", "")), "")
                    unmatched += sc == ""
                    blank = lambda v: "" if (v or "").strip() in ("", "-") else v.strip()  # noqa: E731 CONTRACT: empty = missing
                    w.writerow([r["sample"], r["drug"].strip(), r["drug class"].strip(), m, basis, sc, blank(r["clinical category"]),
                                blank(r["phenotype"]), blank(r["evidence grade"]), blank(r["ruleIDs"]),
                                blank(r["combo rules"]), r["organism"]])
                    n += 1
    return n, unmatched


SUBCLASS_MAP = "amrfp_to_card_drugs_classes.txt"


def amr_subclasses(allin):
    """AMRFinderPlus Subclass values of AMR rows, split on '/' exactly as the AMRrules engine does."""
    out = set()
    with open(allin, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if (r.get("Element type") or r.get("Type")) == "AMR":
                out.update((r.get("Subclass") or "").split("/"))
    return out


def card_for_subclass(subclass, drug_class_map):
    """(drug, class, how) for an AMRFinderPlus Subclass from AMRrules' own CARD vocabulary: an exact CARD drug
    name, else an exact CARD drug class name ('<x>' or '<x> antibiotic'), else the one CARD class starting with
    '<x> ' (e.g. 'penicillin beta-lactam'); otherwise ('-', '-'), which AMRrules reports as an unassigned marker."""
    s = subclass.strip().lower().replace("_", " ")
    if not s:
        return "-", "-", "empty Subclass"
    drugs = {d.lower(): (d, c) for d, c in drug_class_map.items()}
    if s in drugs:
        return drugs[s][0], drugs[s][1], "CARD drug name"
    classes = sorted(set(drug_class_map.values()))
    for c in classes:
        if c.lower() in (s, s + " antibiotic"):
            return "-", c, "CARD drug class name"
    pref = [c for c in classes if c.lower().startswith(s + " ")]
    if len(pref) == 1:
        return "-", pref[0], "unique CARD drug class starting with the Subclass"
    return "-", "-", "no CARD match: unassigned marker"


def complete_subclass_map(local, allin):
    """AMRrules v1.0.1 crashes (None.get) on an AMR call whose Subclass is missing from its AMRFinderPlus -> CARD
    map when no rule matches it, e.g. Subclasses added in newer AMRFinderPlus databases. Add every missing Subclass
    to the run's private copy of the map (the engine itself is unchanged) and return what was added."""
    sys.path.insert(0, local)
    from amrrules.resources import ResourceManager                # noqa: E402
    rm = ResourceManager()
    path = os.path.join(str(rm.dir), SUBCLASS_MAP)
    with open(path, newline="") as fh:
        known = {r["AFP_Subclass"] for r in csv.DictReader(fh, delimiter="\t")}
    missing = sorted(amr_subclasses(allin) - known)
    added = []
    if missing:
        dmap = rm.get_card_drug_class_map()
        with open(path, "rb") as fh:     # upstream's file has no final newline: do not glue a row onto the last one
            fh.seek(0, os.SEEK_END)
            ends_nl = fh.tell() == 0 or (fh.seek(-1, os.SEEK_END) or fh.read(1)) == b"\n"
        with open(path, "a") as fh:
            if not ends_nl:
                fh.write("\n")
            for sub in missing:
                drug, dclass, how = card_for_subclass(sub, dmap)
                fh.write(f"{sub}\t{drug}\t-\t{dclass}\n")
                added.append((sub, drug, dclass, how))
                print(f"[run_amrrules] AMRFinderPlus Subclass {sub!r} not in AMRrules' map: drug {drug!r}, "
                      f"class {dclass!r} ({how})", file=sys.stderr)
    return added


def engine_exit_code(returncode):
    """Exit code for a failed engine run: 128 + signal when it was killed (subprocess reports -signal), else 1."""
    return 128 - returncode if returncode < 0 else 1


def split_chunks(allin, samples, size, root):
    """Split the concatenated AMRFinderPlus table into chunks of `size` genomes (header repeated); return
    [(input file, output dir)]. AMRrules interprets each genome on its own, so chunked runs give the same rows."""
    os.makedirs(root, exist_ok=True)
    size = size if size and size > 0 else len(samples) or 1
    groups = [samples[i:i + size] for i in range(0, len(samples), size)] or [[]]
    which = {s: k for k, g in enumerate(groups) for s in g}
    paths = [(os.path.abspath(os.path.join(root, f"chunk_{k + 1}.tsv")), os.path.abspath(os.path.join(root, f"chunk_{k + 1}")))
             for k in range(len(groups))]
    fhs = [open(p, "w") for p, _ in paths]
    try:
        with open(allin) as fh:
            header = fh.readline()
            for f in fhs:
                f.write(header)
            for line in fh:
                k = which.get(line.split("\t", 1)[0])
                if k is not None:
                    fhs[k].write(line)
    finally:
        for f in fhs:
            f.close()
    for _, d in paths:
        os.makedirs(d, exist_ok=True)
    return paths


def concat_tables(paths, out):
    """Concatenate TSV files with one header; a differing header is an error (engine version mix-up)."""
    header = None
    with open(out, "w") as w:
        for p in paths:
            with open(p) as fh:
                h = fh.readline()
                if header is None:
                    header = h
                    w.write(h)
                elif h != header:
                    sys.exit(f"[run_amrrules] {p}: header differs from the first chunk")
                w.writelines(fh)


def main(argv=None):
    a = parse_args(argv)
    os.makedirs(a.outdir, exist_ok=True)
    local = os.path.abspath("amrrules_local")
    if os.path.exists(local):
        shutil.rmtree(local)
    shutil.copytree(os.path.join(a.pkg, "amrrules"), os.path.join(local, "amrrules"))
    rules_dir = os.path.join(local, "amrrules", "rules")
    with open(os.path.join(rules_dir, "rule_key_file.tsv")) as fh:
        key = dict(ln.rstrip("\r\n").split("\t")[:2] for ln in fh if ln.strip())
    any_rules = sorted(f for f in os.listdir(rules_dir) if f.endswith(".tsv") and f != "rule_key_file.tsv")[0]
    with open(os.path.join(rules_dir, any_rules)) as fh:
        rule_header = fh.readline()

    species_of = read_organisms(a.organism)
    allin = os.path.abspath("amrfinder_all.tsv")
    header, samples = concat_inputs(a.per_genome, allin)
    added = complete_subclass_map(local, allin) if samples else []

    org_of, coverage, empty = {}, {}, {}
    for s in samples:
        sp = species_of.get(s, "")
        org = amrrules_organism(sp, key)
        if org is None:   # empty ruleset: drug mapping only, every call is 'no rule'
            org = f"s__{' '.join(sp.split()[:2])}" if sp.strip() else "s__unknown"
            stem = "norules_" + "".join(c if c.isalnum() else "_" for c in org[3:])
            empty[org] = stem
        org_of[s] = org
        c = coverage.setdefault(sp, {"species": sp, "amrrules_organism": org,
                                     "ruleset": "none" if org in empty else key[org] + ".tsv",
                                     "n_rules": 0, "n_genomes": 0})
        c["n_genomes"] += 1
    if empty:
        # AMRrules only accepts organisms named in some rule row, so each unsupported species gets ONE placeholder
        # row whose 'variation type' never equals a parsed AMRFinderPlus call: it can never match, and the engine
        # simply performs its Subclass -> CARD drug mapping and lists every call under 'markers (no rule)'.
        cols = rule_header.rstrip("\r\n").split("\t")
        with open(os.path.join(rules_dir, "rule_key_file.tsv"), "a") as fh:
            for org, stem in empty.items():
                row = {c: "-" for c in cols}
                row.update({"ruleID": "NORULESET", "organism": org, "variation type": NO_RULESET_VARIATION})
                with open(os.path.join(rules_dir, stem + ".tsv"), "w") as rf:
                    rf.write(rule_header.rstrip("\r\n") + "\n" + "\t".join(row[c] for c in cols) + "\n")
                fh.write(f"{org}\t{stem}\n")
    for c in coverage.values():
        if c["ruleset"] != "none":
            with open(os.path.join(rules_dir, c["ruleset"])) as fh:
                ix = fh.readline().rstrip("\r\n").split("\t").index("organism")
                c["n_rules"] = sum(1 for ln in fh if ln.rstrip("\r\n").split("\t")[ix] == c["amrrules_organism"])

    out_int = os.path.join(a.outdir, "amrrules_interpreted.tsv")
    out_sum = os.path.join(a.outdir, "amrrules_genome_summary.tsv")
    if samples:
        orgfile = os.path.abspath("amrrules_organisms.tsv")
        with open(orgfile, "w") as fh:
            fh.writelines(f"{s}\t{org_of[s]}\n" for s in samples)
        env = dict(os.environ, PYTHONPATH=local + os.pathsep + os.environ.get("PYTHONPATH", ""))
        chunks = split_chunks(allin, samples, a.chunk_size, "amrrules_raw")
        for i, (cin, cdir) in enumerate(chunks, 1):
            cmd = [a.python, "-m", "amrrules", "--input", cin, "--organism-file", orgfile, "--output-prefix", "amrrules",
                   "-d", cdir, "--no-rule-interpretation", "none", "--annot-opts", "full"]
            r = subprocess.run(cmd, env=env, capture_output=True, text=True)
            sys.stderr.write(r.stdout[-4000:] + r.stderr[-4000:])
            if r.returncode != 0:
                # killed by a signal (e.g. SIGKILL from the scheduler's memory limit): exit 128 + signal, so that
                # Nextflow's errorStrategy retries with more memory (137 is in the retried exit codes)
                code = engine_exit_code(r.returncode)
                print(f"[run_amrrules] amrrules failed on chunk {i}/{len(chunks)} (exit {r.returncode})"
                      + (" - killed by a signal, probably out of memory" if r.returncode < 0 else ""), file=sys.stderr)
                sys.exit(code)
            print(f"[run_amrrules] chunk {i}/{len(chunks)} done", file=sys.stderr)
        concat_tables([os.path.join(d, "amrrules_interpreted.tsv") for _, d in chunks], out_int)
        concat_tables([os.path.join(d, "amrrules_genome_summary.tsv") for _, d in chunks], out_sum)
    else:   # no genomes: header-only outputs so downstream steps still run
        open(out_int, "w").write((header or "Name\n").rstrip("\n") + "\n")
        open(out_sum, "w").write("\t".join(["sample", "drug", "drug class", "clinical category", "phenotype",
                                            "evidence grade", "markers (non-S)", "markers (no rule)", "markers (S)",
                                            "ruleIDs", "combo rules", "organism"]) + "\n")

    nm, unm = write_markers(out_int, out_sum, os.path.join(a.outdir, "amrrules_markers.tsv"))
    if unm:
        print(f"[run_amrrules] warning: {unm}/{nm} markers without a matching AMRFinderPlus row (scope empty)", file=sys.stderr)

    with open(os.path.join(a.outdir, "amrrules_coverage.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["species", "amrrules_organism", "ruleset", "n_rules", "n_genomes"],
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(coverage.values(), key=lambda c: c["species"]))

    sys.path.insert(0, local)
    from amrrules.resources import ResourceManager                # noqa: E402
    rm = ResourceManager()
    n = card_drug_table(str(rm.dir), rm.get_card_drug_class_map(), os.path.join(a.outdir, "card_drugs.tsv"))
    with open(os.path.join(a.outdir, "amrrules_version.txt"), "w") as fh:
        fh.write("item\tversion\turl\tsha256\n")
        prov = os.path.join(a.pkg, "provenance.tsv")
        if os.path.exists(prov):     # AMRrules source tag, RefGene hierarchy, CARD ontology/data (with sha256)
            with open(prov) as pf:
                next(pf)
                fh.writelines(ln.rstrip("\r\n") + "\n" for ln in pf)
        fh.write(f"AMRFinderPlus database used by AMRrules\t{rm.get_amrfp_db_version()}\t\t\n")
        for sub, drug, dclass, how in added:    # Subclasses added to the run's copy of the AMRrules map
            fh.write(f"AMRFinderPlus Subclass added to AMRrules map\t{sub} -> drug {drug}, class {dclass} ({how})\t\t\n")
    print(f"[run_amrrules] {len(samples)} genomes; species with rules: "
          f"{sum(c['ruleset'] != 'none' for c in coverage.values())}/{len(coverage)}; CARD drugs {n}", file=sys.stderr)


if __name__ == "__main__":
    main()
