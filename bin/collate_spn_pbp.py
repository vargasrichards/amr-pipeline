#!/usr/bin/env python3
"""Collate CDC PBP predictor (spn-pbp-amr) results into tables (docs/CONTRACT.md spn_pbp/).

Inputs : --json DIR (<sample>.pbp.json, the predictor's own JSON, as files or inside the SPN_PBP batch archives
         DIR/*.tar), --status FILE(s) (spn_pbp_status.tsv),
         --provenance provenance.tsv of the provisioned predictor, --samples qc_pass.tsv (optional universe).
Outputs (--outdir):
  spn_pbp_predictions.tsv  one row per genome: sample, status, then every predictor field verbatim
                           (pbp1a, pbp2b, pbp2x, penMic, penMeningitis, penNonMeningitis, amxMic, amx, memMic, mem,
                           ctxMic, ctxMeningitis, ctxNonMeningitis, croMic, croMeningitis, croNonMeningitis, cxmMic, cxm)
  spn_pbp_calls.tsv        long form: sample, antibiotic, mic, context, category. antibiotic is the predictor's drug
                           code spelt out (pen penicillin, amx amoxicillin, mem meropenem, ctx cefotaxime,
                           cro ceftriaxone, cxm cefuroxime); context is the predictor's own label
                           (meningitis / non-meningitis, or 'single' when it reports one category). MIC strings and
                           S/I/R categories are copied unchanged ('NF' = PBP not found, 'NEW' allele etc. kept).
  spn_pbp_version.txt      predictor tag, URL and sha256
Standard library only.
"""
import argparse
import csv
import glob
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import amrlib as L  # noqa: E402  (bin/amrlib.py: batch archives)

DRUGS = {"pen": "penicillin", "amx": "amoxicillin", "mem": "meropenem", "ctx": "cefotaxime",
         "cro": "ceftriaxone", "cxm": "cefuroxime"}
FIELDS = ["pbp1a", "pbp2b", "pbp2x", "penMic", "penMeningitis", "penNonMeningitis", "amxMic", "amx", "memMic", "mem",
          "ctxMic", "ctxMeningitis", "ctxNonMeningitis", "croMic", "croMeningitis", "croNonMeningitis", "cxmMic", "cxm"]


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--json", required=True)
    p.add_argument("--status", nargs="*", default=[])
    p.add_argument("--provenance")
    p.add_argument("--samples", help="qc_pass.tsv: restricts/defines the genome universe (S. pneumoniae rows only)")
    p.add_argument("--outdir", default=".")
    return p.parse_args(argv)


def read_status(paths):
    st = {}
    for p in paths:
        for f in (sorted(glob.glob(os.path.join(p, "*.tsv"))) if os.path.isdir(p) else [p]):
            with open(f) as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    st[r["sample"]] = (r["status"], r.get("message") or "")
    return st


def main(argv=None):
    a = parse_args(argv)
    os.makedirs(a.outdir, exist_ok=True)
    status = read_status(a.status)
    res = {}
    for f in L.list_files(a.json, (".pbp.json",)):
        s = L.sample_from_path(f, (".pbp.json",))
        with L.open_text(f) as fh:
            res[s] = json.load(fh)
    samples = sorted(set(res) | set(status))
    extra = sorted({k for r in res.values() for k in r} - set(FIELDS))
    cols = ["sample", "status", "message"] + FIELDS + extra
    with open(os.path.join(a.outdir, "spn_pbp_predictions.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for s in samples:
            r = res.get(s, {})
            stv, msg = status.get(s, ("ok" if s in res else "missing", ""))
            w.writerow([s, stv, msg] + [r.get(k, "") for k in FIELDS + extra])
    n_calls = 0
    with open(os.path.join(a.outdir, "spn_pbp_calls.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "antibiotic", "mic", "context", "category"])
        for s in samples:
            r = res.get(s)
            if not r:
                continue
            for code, drug in DRUGS.items():
                mic = r.get(f"{code}Mic", "")
                pairs = [("meningitis", r.get(f"{code}Meningitis")), ("non-meningitis", r.get(f"{code}NonMeningitis"))]
                pairs = [(c, v) for c, v in pairs if v is not None] or [("single", r.get(code, ""))]
                for ctx, cat in pairs:
                    w.writerow([s, drug, mic, ctx, cat])
                    n_calls += 1
    with open(os.path.join(a.outdir, "spn_pbp_version.txt"), "w") as fh:
        if a.provenance and os.path.exists(a.provenance):
            fh.write(open(a.provenance).read())
        else:
            fh.write("item\tversion\turl\tsha256\nspn-pbp-amr\tunknown\t\t\n")
    n_ok = sum(1 for s in samples if s in res)
    print(f"[collate_spn_pbp] genomes {len(samples)}; typed {n_ok}; calls {n_calls}", file=sys.stderr)


if __name__ == "__main__":
    main()
