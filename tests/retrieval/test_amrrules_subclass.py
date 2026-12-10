"""Unit tests for the AMRFinderPlus Subclass -> CARD map completion in bin/run_amrrules.py (offline, stub package)."""
import csv, os, sys, tempfile, textwrap, unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "bin"))
import run_amrrules as ra   # noqa: E402

CARD = {"amikacin": "aminoglycoside antibiotic", "benzylpenicillin": "penicillin beta-lactam",
        "oxacillin": "penicillin beta-lactam", "mupirocin": "mupirocin-like antibiotic",
        "cefoxitin": "cephamycin", "imipenem": "carbapenem"}


def stub_package(root):
    """Minimal importable 'amrrules' package whose ResourceManager reads resources/ and returns CARD above."""
    pkg = os.path.join(root, "amrrules")
    os.makedirs(os.path.join(pkg, "resources"))
    open(os.path.join(pkg, "__init__.py"), "w").close()
    with open(os.path.join(pkg, "resources.py"), "w") as fh:
        fh.write(textwrap.dedent(f"""
            from pathlib import Path
            class ResourceManager:
                def __init__(self):
                    self.dir = Path(__file__).parent / "resources"
                def get_card_drug_class_map(self):
                    return {CARD!r}
        """))
    with open(os.path.join(pkg, "resources", ra.SUBCLASS_MAP), "w") as fh:
        fh.write("AFP_Subclass\tCARD drug\tCARD ARO\tCARD drug class\n"
                 "AMIKACIN\tamikacin\tARO:0000013\taminoglycoside antibiotic\n"
                 "MACROLIDE\t-\tARO:3000158\tmacrolide antibiotic")      # no final newline, as upstream


class SubclassMap(unittest.TestCase):
    def test_card_lookup_order(self):
        self.assertEqual(ra.card_for_subclass("OXACILLIN", CARD)[:2], ("oxacillin", "penicillin beta-lactam"))
        self.assertEqual(ra.card_for_subclass("CARBAPENEM", CARD)[:2], ("-", "carbapenem"))
        self.assertEqual(ra.card_for_subclass("AMINOGLYCOSIDE", CARD)[:2], ("-", "aminoglycoside antibiotic"))
        self.assertEqual(ra.card_for_subclass("PENICILLIN", CARD)[:2], ("-", "penicillin beta-lactam"))
        self.assertEqual(ra.card_for_subclass("UNKNOWNICIN", CARD)[:2], ("-", "-"))
        self.assertEqual(ra.card_for_subclass("", CARD)[:2], ("-", "-"))

    def test_complete_map_adds_only_missing_amr_subclasses(self):
        d = tempfile.mkdtemp()
        local = os.path.join(d, "amrrules_local")
        stub_package(local)
        allin = os.path.join(d, "all.tsv")
        with open(allin, "w") as fh:
            fh.write("Name\tElement symbol\tType\tClass\tSubclass\n"
                     "s1\tblaZ\tAMR\tBETA-LACTAM\tPENICILLIN\n"
                     "s1\taac\tAMR\tAMINOGLYCOSIDE\tAMIKACIN/OXACILLIN\n"
                     "s1\tmerA\tSTRESS\tMERCURY\tMERCURY\n"            # not AMR: ignored by AMRrules
                     "s2\term\tAMR\tMACROLIDE\tMACROLIDE\n")
        sys.modules.pop("amrrules", None); sys.modules.pop("amrrules.resources", None)
        try:
            added = ra.complete_subclass_map(local, allin)
        finally:
            sys.path.remove(local)
            sys.modules.pop("amrrules", None); sys.modules.pop("amrrules.resources", None)
        self.assertEqual([a[0] for a in added], ["OXACILLIN", "PENICILLIN"])
        with open(os.path.join(local, "amrrules", "resources", ra.SUBCLASS_MAP), newline="") as fh:
            rows = {r["AFP_Subclass"]: r for r in csv.DictReader(fh, delimiter="\t")}
        self.assertEqual(rows["PENICILLIN"]["CARD drug class"], "penicillin beta-lactam")
        self.assertEqual(rows["OXACILLIN"]["CARD drug"], "oxacillin")
        self.assertNotIn("MERCURY", rows)
        self.assertEqual(rows["MACROLIDE"]["CARD drug class"], "macrolide antibiotic")   # last row left intact


class Chunks(unittest.TestCase):
    def test_split_and_concat_reproduce_the_input(self):
        d = tempfile.mkdtemp()
        allin = os.path.join(d, "all.tsv")
        rows = [f"s{i}\tgene{j}\n" for i in range(1, 6) for j in range(2)]       # 5 genomes x 2 hits
        with open(allin, "w") as fh:
            fh.write("Name\tElement symbol\n" + "".join(rows))
        samples = [f"s{i}" for i in range(1, 6)]
        chunks = ra.split_chunks(allin, samples, 2, os.path.join(d, "raw"))
        self.assertEqual(len(chunks), 3)                                          # 2 + 2 + 1 genomes
        for cin, cdir in chunks:
            self.assertTrue(os.path.isdir(cdir))
            with open(cin) as fh:
                self.assertEqual(fh.readline(), "Name\tElement symbol\n")
        with open(chunks[2][0]) as fh:
            self.assertEqual(fh.read().count("s5\t"), 2)
        out = os.path.join(d, "merged.tsv")
        ra.concat_tables([c for c, _ in chunks], out)
        with open(out) as fh:
            self.assertEqual(fh.read(), "Name\tElement symbol\n" + "".join(rows))
        self.assertEqual(len(ra.split_chunks(allin, samples, 0, os.path.join(d, "raw0"))), 1)   # 0 = one run

    def test_concat_rejects_header_mismatch(self):
        d = tempfile.mkdtemp()
        a, b = os.path.join(d, "a"), os.path.join(d, "b")
        open(a, "w").write("x\ty\n1\t2\n"); open(b, "w").write("x\tz\n3\t4\n")
        with self.assertRaises(SystemExit):
            ra.concat_tables([a, b], os.path.join(d, "o"))

    def test_killed_engine_exits_137_for_a_retry(self):
        import subprocess
        r = subprocess.run([sys.executable, "-c", "import os, signal; os.kill(os.getpid(), signal.SIGKILL)"])
        self.assertEqual(r.returncode, -9)
        self.assertEqual(ra.engine_exit_code(r.returncode), 137)
        self.assertEqual(ra.engine_exit_code(2), 1)


if __name__ == "__main__":
    unittest.main()
