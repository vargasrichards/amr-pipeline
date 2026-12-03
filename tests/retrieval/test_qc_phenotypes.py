"""Unit tests for bin/qc_summary.py (CheckM merging, fail labels, species reference) and the BV-BRC phenotype
collapse in bin/fetch_genomes.py.  All inputs are synthetic; no network.

Run:  python -m pytest tests/retrieval -q      (or: python -m unittest discover -s tests/retrieval)
"""
import csv, os, sys, tempfile, unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "bin"))
import qc_summary as qs      # noqa: E402
import fetch_genomes as fg   # noqa: E402


def args(**kw):
    """Default qc_summary thresholds (parse_args with only --manifest) updated with kw."""
    a = qs.parse_args(["--manifest", "x"])
    for k, v in kw.items():
        setattr(a, k, v)
    return a


def rec(**kw):
    """A passing QC record; override fields with kw."""
    r = dict(completeness=99.0, contamination=1.0, n_contigs=50, n50=80000, length=2.1e6, gc=39.7, n_fraction=0.0,
             length_ratio=1.0, gc_delta=0.0, skani_run=False, skani_ani=None, skani_af=None, ani_status="OK",
             atypical=False, species="Streptococcus pneumoniae")
    r.update(kw)
    return r


class CheckmMerge(unittest.TestCase):
    def test_missing_mode(self):
        self.assertEqual(qs.merge_checkm((98, 1), (90, 3), "missing"), (98, 1, "reported"))
        self.assertEqual(qs.merge_checkm((None, None), (90, 3), "missing"), (90, 3, "checkm2"))
        self.assertEqual(qs.merge_checkm((None, None), None, "missing"), (None, None, "none"))

    def test_all_mode_prefers_checkm2_but_falls_back(self):
        self.assertEqual(qs.merge_checkm((98, 1), (90, 3), "all"), (90, 3, "checkm2"))
        self.assertEqual(qs.merge_checkm((98, 1), None, "all"), (98, 1, "reported"))

    def test_none_mode_ignores_checkm2(self):
        self.assertEqual(qs.merge_checkm((None, None), (90, 3), "none"), (None, None, "none"))
        self.assertEqual(qs.merge_checkm((98, 1), (90, 3), "none"), (98, 1, "reported"))

    def test_half_reported_counts_as_missing(self):
        self.assertTrue(qs.needs_checkm2((98, None), "missing"))
        self.assertFalse(qs.needs_checkm2((98, 1), "missing"))
        self.assertTrue(qs.needs_checkm2((98, 1), "all"))
        self.assertFalse(qs.needs_checkm2((None, None), "none"))


class FailReasons(unittest.TestCase):
    def test_pass(self):
        self.assertEqual(qs.fail_reasons(rec(), args()), [])

    def test_each_label(self):
        a = args()
        cases = {
            "completeness": rec(completeness=89.9), "contamination": rec(contamination=5.1),
            "contigs": rec(n_contigs=501), "n50": rec(n50=19999), "length": rec(length_ratio=1.26),
            "gc": rec(gc_delta=-1.6), "n_fraction": rec(n_fraction=0.06), "ani_failed": rec(ani_status="Failed"),
            "atypical": rec(atypical=True), "no_checkm": rec(completeness=None, contamination=None),
            "skani_species": rec(skani_run=True, skani_ani=94.5, skani_af=70),
        }
        for label, r in cases.items():
            self.assertEqual(qs.fail_reasons(r, a), [label], label)
        for label in cases:
            self.assertIn(label, qs.FAIL_LABELS)

    def test_boundaries_inclusive(self):
        r = rec(completeness=90, contamination=5, n_contigs=500, n50=20000, length_ratio=0.75, gc_delta=1.5,
                n_fraction=0.05, skani_run=True, skani_ani=95, skani_af=50)
        self.assertEqual(qs.fail_reasons(r, args()), [])

    def test_skani_no_hit_and_low_af(self):
        self.assertEqual(qs.fail_reasons(rec(skani_run=True), args()), ["skani_species"])
        self.assertEqual(qs.fail_reasons(rec(skani_run=True, skani_ani=99, skani_af=40), args()), ["skani_species"])

    def test_switches(self):
        self.assertEqual(qs.fail_reasons(rec(completeness=None, contamination=None), args(allow_missing_checkm=True)), [])
        self.assertEqual(qs.fail_reasons(rec(ani_status="Failed"), args(fail_ani_mismatch=False)), [])
        self.assertEqual(qs.fail_reasons(rec(atypical=True), args(allow_atypical=True)), [])
        self.assertEqual(qs.fail_reasons(rec(length=None, length_ratio=None), args()), ["length"])
        self.assertEqual(qs.fail_reasons(rec(n50=1000), args(min_n50=0)), [])

    def test_species_filter(self):
        self.assertEqual(qs.fail_reasons(rec(), args(target_species="Streptococcus mitis")), ["species_filter"])
        self.assertEqual(qs.fail_reasons(rec(), args(target_species="streptococcus pneumoniae")), [])
        self.assertEqual(qs.fail_reasons(rec(), args(exclude_species="pneumoniae")), ["species_filter"])
        self.assertEqual(qs.fail_reasons(rec(), args(include_species="^Escherichia")), ["species_filter"])


class SpeciesReference(unittest.TestCase):
    def test_candidates_preferred_then_downloaded(self):
        cands = [dict(tier="high", species="A b", genome_length=str(2e6 + i), gc_percent="40") for i in range(10)]
        cands += [dict(tier="low", species="A b", genome_length="9e6", gc_percent="60")]      # ignored: low tier
        dl = [("A_b", 3e6, 41.0)] * 12 + [("C_d", 1e6, 50.0)] * 3
        ref = qs.species_reference(cands, dl, 10)
        self.assertEqual(ref["A_b"][2:], ("candidates", 10))
        self.assertAlmostEqual(ref["A_b"][0], 2e6 + 4.5)
        self.assertNotIn("C_d", ref)                                            # too few genomes
        ref = qs.species_reference([], dl, 10)
        self.assertEqual(ref["A_b"], (3e6, 41.0, "downloaded", 12))


class Readers(unittest.TestCase):
    def test_seqkit_sum_n_and_names(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "s.tsv")
            with open(p, "w") as fh:
                fh.write("file\tnum_seqs\tsum_len\tN50\tGC(%)\tsum_gap\tsum_n\n")
                fh.write("genomes/GCA_000000001.1.fna.gz\t10\t2000000\t90000\t39.5\t0\t2000\n")
            s = qs.read_seqkit([p])["GCA_000000001.1"]
            self.assertEqual((s["n_contigs"], s["length"], s["n50"], s["gc"]), (10, 2e6, 90000, 39.5))
            self.assertAlmostEqual(s["n_fraction"], 0.001)

    def test_end_to_end_contract_columns(self):
        with tempfile.TemporaryDirectory() as d:
            def w(name, text):
                with open(os.path.join(d, name), "w") as fh:
                    fh.write(text)
            w("man.tsv", "requested\torganism\tfna_path\nGCA_000000001.1\tStreptococcus pneumoniae\t/x/GCA_000000001.1.fna.gz\n"
                         "GCA_000000002.1\tStreptococcus pneumoniae\t/x/GCA_000000002.1.fna.gz\n")
            w("sk.tsv", "file\tnum_seqs\tsum_len\tN50\tGC(%)\tsum_n\n"
                        "GCA_000000001.1.fna.gz\t40\t2100000\t95000\t39.7\t0\nGCA_000000002.1.fna.gz\t40\t2100000\t95000\t39.7\t0\n")
            # synthetic CheckM2 report for the genome without reported values
            w("ck.tsv", "Name\tCompleteness\tContamination\nGCA_000000002.1\t97.5\t0.6\n")
            w("cand.tsv", "accession\tpaired_accession\tspecies\torganism\ttier\tcheckm_completeness\tcheckm_contamination\t"
                          "ani_status\tatypical\tgenome_length\tgc_percent\n"
                          "GCA_000000001.1\t\tStreptococcus pneumoniae\tStreptococcus pneumoniae\thigh\t99\t1\tOK\tfalse\t2100000\t39.7\n"
                          "GCA_000000002.1\t\tStreptococcus pneumoniae\tStreptococcus pneumoniae\tunassessed\t\t\tOK\tfalse\t2100000\t39.7\n")
            out = os.path.join(d, "out")
            qs.main(["--manifest", os.path.join(d, "man.tsv"), "--seqkit", os.path.join(d, "sk.tsv"),
                     "--candidates", os.path.join(d, "cand.tsv"), "--checkm2", os.path.join(d, "ck.tsv"),
                     "--checkm2-mode", "missing", "--min-species-n", "2", "--outdir", out])
            with open(os.path.join(out, "qc_summary.tsv")) as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(list(rows[0].keys()), qs.QC_COLS)
            self.assertEqual([(r["checkm_source"], r["completeness"], r["qc_status"]) for r in rows],
                             [("reported", "99", "pass"), ("checkm2", "97.5", "pass")])
            self.assertEqual(rows[0]["length_ratio"], "1")
            todo = os.path.join(d, "todo.txt")
            qs.main(["--manifest", os.path.join(d, "man.tsv"), "--candidates", os.path.join(d, "cand.tsv"),
                     "--checkm2-mode", "missing", "--write-checkm2-todo", todo])
            with open(todo) as fh:
                self.assertEqual(fh.read().split(), ["GCA_000000002.1"])


class Phenotypes(unittest.TestCase):
    def test_normalise(self):
        self.assertEqual(fg.normalise_phenotype(" resistant "), "Resistant")
        self.assertEqual(fg.normalise_phenotype("Non-susceptible"), "Nonsusceptible")
        self.assertEqual(fg.normalise_phenotype("Susceptible-dose dependent"), "Intermediate")
        self.assertEqual(fg.normalise_phenotype(""), "")
        self.assertEqual(fg.normalise_phenotype("Not defined"), "")

    def test_collapse(self):
        lab, comp = "Laboratory Method", "Computational Method"
        rows = [dict(requested="S1", antibiotic="Penicillin", resistant_phenotype="Resistant", evidence=lab),
                dict(requested="S1", antibiotic="penicillin", resistant_phenotype="Resistant", evidence=lab),
                dict(requested="S1", antibiotic="erythromycin", resistant_phenotype="Resistant", evidence=lab),
                dict(requested="S1", antibiotic="erythromycin", resistant_phenotype="Susceptible", evidence=lab),
                dict(requested="S1", antibiotic="tetracycline", resistant_phenotype="Resistant", evidence=comp),
                dict(requested="S2", antibiotic="ceftriaxone", resistant_phenotype="", evidence=lab),
                dict(requested="S2", antibiotic="ceftriaxone", resistant_phenotype="Intermediate", evidence=lab)]
        got = fg.collapse_phenotypes(rows)
        self.assertEqual(got, [
            dict(sample="S1", antibiotic="erythromycin", phenotype="conflict", n_records="2"),
            dict(sample="S1", antibiotic="penicillin", phenotype="Resistant", n_records="2"),
            dict(sample="S2", antibiotic="ceftriaxone", phenotype="Intermediate", n_records="1")])


if __name__ == "__main__":
    unittest.main()
