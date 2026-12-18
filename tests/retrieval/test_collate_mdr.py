"""Unit tests for the AMRrules-aware multidrug_3plus count in bin/collate_amrfinder.py (offline).

A call that every matched AMRrules rule puts in clinical category S must stay in every table but must not count
towards multidrug_3plus; a call with any I/R rule, a call with no rule, and species without a ruleset must count.
Run:  python -m unittest discover -s tests/retrieval
"""
import os, sys, tempfile, unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "bin"))
import collate_amrfinder as ca   # noqa: E402
import amrlib as L               # noqa: E402

REPO = os.path.join(os.path.dirname(__file__), "..", "..")
AMR_COLS = ["Name", "Contig id", "Start", "Stop", "Strand", "Element symbol", "Element name", "Scope", "Type",
            "Subtype", "Class", "Subclass", "Method", "% Coverage of reference", "% Identity to reference",
            "Hierarchy node"]
# gene, class, subclass: four multidrug_3plus groups (beta-lactam, tetracycline, aminoglycoside, sulfonamide),
# so dropping one call still leaves three and dropping two does not
CALLS = [("blaX", "BETA-LACTAM", "CEPHALOSPORIN"), ("tetX", "TETRACYCLINE", "TETRACYCLINE"),
         ("aacX", "AMINOGLYCOSIDE", "AMIKACIN"), ("sulX", "SULFONAMIDE", "SULFONAMIDE")]


def amrfinder_tsv(path, sample, calls):
    rows = ["\t".join(AMR_COLS)]
    for i, (gene, cls, sub) in enumerate(calls):
        start = 100 + 1000 * i
        rows.append("\t".join([sample, "contig1", str(start), str(start + 500), "+", gene, gene + " protein",
                               "core", "AMR", "AMR", cls, sub, "EXACT", "100.00", "100.00", "node_" + gene]))
    open(path, "w").write("\n".join(rows) + "\n")


def interpreted_tsv(path, sample, calls, rules):
    """AMRrules interpreted rows: rules maps gene -> list of (gene context, phenotype, clinical category)."""
    cols = AMR_COLS + ["ruleID", "gene context", "phenotype", "clinical category", "drug", "drug class"]
    rows = ["\t".join(cols)]
    for i, (gene, cls, sub) in enumerate(calls):
        start = 100 + 1000 * i
        base = [sample, "contig1", str(start), str(start + 500), "+", gene, gene + " protein", "core", "AMR",
                "AMR", cls, sub, "EXACT", "100.00", "100.00", "node_" + gene]
        for j, (ctx, ph, cat) in enumerate(rules.get(gene, [])):
            rows.append("\t".join(base + [f"{gene}{j}", ctx, ph, cat, sub.lower(), cls.lower()]))
    open(path, "w").write("\n".join(rows) + "\n")


def run(tmp, species, rules, ruleset="Test_organism"):
    """Run collate_amrfinder on one genome and return its genome-summary row plus the hits table."""
    per = os.path.join(tmp, "per_genome"); os.makedirs(per, exist_ok=True)
    out = os.path.join(tmp, "out")
    amrfinder_tsv(os.path.join(per, "GCA_000000001.1.amrfinder.tsv"), "GCA_000000001.1", CALLS)
    open(os.path.join(tmp, "qc_pass.tsv"), "w").write("sample\tspecies\nGCA_000000001.1\t%s\n" % species)
    open(os.path.join(tmp, "organism.tsv"), "w").write("sample\tspecies\torganism\nGCA_000000001.1\t%s\tnone\n" % species)
    argv = ["--per-genome", per, "--samples", os.path.join(tmp, "qc_pass.tsv"),
            "--organism", os.path.join(tmp, "organism.tsv"), "--outdir", out,
            "--class-map", os.path.join(REPO, "assets", "drug_class_map.tsv"),
            "--aliases", os.path.join(REPO, "assets", "gene_aliases.tsv"),
            "--intrinsic", os.path.join(REPO, "assets", "intrinsic_genes.tsv")]
    if rules is not None:
        interp, cov = os.path.join(tmp, "interpreted.tsv"), os.path.join(tmp, "coverage.tsv")
        interpreted_tsv(interp, "GCA_000000001.1", CALLS, rules)
        open(cov, "w").write("species\tamrrules_organism\truleset\tn_rules\tn_genomes\n"
                             "%s\ts__%s\t%s\t3\t1\n" % (species, species, ruleset))
        argv += ["--amrrules-interpreted", interp, "--amrrules-coverage", cov]
    ca.main(argv)
    summary = L.read_tsv(os.path.join(out, "amrfinder_genome_summary.tsv"))[0]
    hits = L.read_tsv(os.path.join(out, "amrfinder_hits.tsv"))
    return summary, hits


class MultidrugFlag(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def test_no_amrrules_counts_every_class(self):
        s, h = run(self.tmp, "Streptococcus pneumoniae", None)
        self.assertEqual(s["multidrug_3plus"], "true")
        self.assertGreaterEqual(int(s["n_classes"]), 4)
        self.assertEqual(sum(r["passes_filter"] == "true" for r in h), len(CALLS))

    def test_rule_s_calls_do_not_count_but_are_kept(self):
        """Two of the three calls are susceptible by rule: below three groups, but still in every table."""
        rules = {"blaX": [("acquired", "nonwildtype", "S")], "tetX": [("acquired", "nonwildtype", "S")],
                 "aacX": [("acquired", "nonwildtype", "S")], "sulX": [("acquired", "nonwildtype", "R")]}
        base, _ = run(tempfile.mkdtemp(), "Test organism", None)
        s, h = run(self.tmp, "Test organism", rules)
        self.assertEqual(base["multidrug_3plus"], "true")
        self.assertEqual(s["multidrug_3plus"], "false")
        self.assertEqual(s["classes"], base["classes"], "rule-S calls stay in classes/n_classes")
        self.assertEqual(s["n_classes"], base["n_classes"])
        self.assertEqual(s["n_hits"], str(len(CALLS)))
        self.assertEqual(sum(r["passes_filter"] == "true" for r in h), len(CALLS),
                         "rule-S calls are not filtered out")
        self.assertNotIn("no_resistance", h[0], "no_resistance is not a CONTRACT column")

    def test_any_non_s_rule_still_counts(self):
        """A call with rules for several drugs counts unless every one of them says S."""
        rules = {"blaX": [("acquired", "nonwildtype", "S"), ("acquired", "nonwildtype", "I")],
                 "tetX": [("acquired", "nonwildtype", "R")], "aacX": [("acquired", "nonwildtype", "R")],
                 "sulX": [("acquired", "nonwildtype", "S")]}
        s, _ = run(self.tmp, "Test organism", rules)
        self.assertEqual(s["multidrug_3plus"], "true",
                         "blaX has an I rule, so its class counts: three groups without the rule-S sulX call")

    def test_calls_without_a_rule_count(self):
        rules = {"blaX": [], "tetX": [], "aacX": [], "sulX": [("acquired", "nonwildtype", "S")]}
        s, _ = run(self.tmp, "Test organism", rules)
        self.assertEqual(s["multidrug_3plus"], "true", "a call AMRrules has no rule for is not susceptible")

    def test_ruleset_none_ignores_the_rules(self):
        """With ruleset 'none' the species has no rules: the AMRrules table must not change the flag."""
        rules = {"blaX": [("acquired", "nonwildtype", "S")], "tetX": [("acquired", "nonwildtype", "S")],
                 "aacX": [("acquired", "nonwildtype", "S")], "sulX": [("acquired", "nonwildtype", "R")]}
        s, _ = run(self.tmp, "Test organism", rules, ruleset="none")
        self.assertEqual(s["multidrug_3plus"], "true")

    def test_intrinsic_calls_are_still_filtered(self):
        rules = {"blaX": [("core", "wildtype", "S")], "tetX": [("acquired", "nonwildtype", "R")],
                 "aacX": [("acquired", "nonwildtype", "R")], "sulX": [("acquired", "nonwildtype", "R")]}
        s, h = run(self.tmp, "Test organism", rules)
        self.assertEqual([r["filter_reason"] for r in h if r["gene"] == "blaX"], ["intrinsic"])
        self.assertEqual(s["n_hits"], str(len(CALLS) - 1))


if __name__ == "__main__":
    unittest.main()
