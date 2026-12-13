"""Unit tests for bin/poppunk_lineages.py: PopPUNK sanitises sample names, so the join must be name-tolerant.

Run:  python -m unittest discover -s tests/retrieval -p 'test_poppunk_lineages.py'
"""
import csv, os, sys, tempfile, unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "bin"))
import poppunk_lineages as pl  # noqa: E402

SAMPLES = ["GCA_013323275.1", "GCF_058412145.1", "GCA_047713025.1"]


def run(tmp, clusters, external=None, samples=SAMPLES):
    """Write the inputs in `tmp`, run main() there and return lineages.csv as a list of dicts."""
    qfile = os.path.join(tmp, "qfile.txt")
    with open(qfile, "w") as fh:
        for s in samples:
            fh.write(f"{s}\tgenomes/{s}.fna.gz\n")
    cl = os.path.join(tmp, "poppunk_assign_clusters.csv")
    with open(cl, "w", newline="") as fh:
        fh.write(clusters)
    ext = ""
    if external is not None:
        ext = os.path.join(tmp, "poppunk_assign_external_clusters.csv")
        with open(ext, "w", newline="") as fh:
            fh.write(external)
    cwd = os.getcwd()
    try:
        os.chdir(tmp)
        pl.main(["--clusters", cl, "--external", ext, "--species", "Enterococcus faecium",
                 "--species-key", "Enterococcus_faecium", "--mode", "assign", "--samples", qfile])
        with open("lineages.csv", newline="") as fh:
            return list(csv.DictReader(fh))
    finally:
        os.chdir(cwd)


class TestPoppunkLineages(unittest.TestCase):
    def test_sanitised_names_are_matched(self):
        # PopPUNK writes GCA_013323275_1 for GCA_013323275.1
        clusters = "Taxon,Cluster\nGCA_013323275_1,1\nGCF_058412145_1,1\nGCA_047713025_1,39\n"
        with tempfile.TemporaryDirectory() as d:
            rows = run(d, clusters)
        self.assertEqual({r["sample"]: r["poppunk_cluster"] for r in rows},
                         {"GCA_013323275.1": "1", "GCF_058412145.1": "1", "GCA_047713025.1": "39"})

    def test_exact_names_still_work(self):
        clusters = "Taxon,Cluster\nGCA_013323275.1,7\n"
        with tempfile.TemporaryDirectory() as d:
            rows = run(d, clusters)
        got = {r["sample"]: r["poppunk_cluster"] for r in rows}
        self.assertEqual(got["GCA_013323275.1"], "7")
        self.assertEqual(got["GCF_058412145.1"], "")        # absent from the cluster table

    def test_external_clusters_are_matched_and_cleaned(self):
        clusters = "Taxon,Cluster\nGCA_013323275_1,1\nGCF_058412145_1,2\nGCA_047713025_1,3\n"
        external = "sample,GPSC\nGCA_013323275_1,12\nGCF_058412145_1,NA\n"
        with tempfile.TemporaryDirectory() as d:
            rows = run(d, clusters, external)
        by = {r["sample"]: r for r in rows}
        self.assertEqual((by["GCA_013323275.1"]["external_scheme"], by["GCA_013323275.1"]["external_cluster"]), ("GPSC", "12"))
        self.assertEqual((by["GCF_058412145.1"]["external_scheme"], by["GCF_058412145.1"]["external_cluster"]), ("", ""))
        self.assertEqual(by["GCA_047713025.1"]["external_cluster"], "")

    def test_ambiguous_sanitised_names_are_not_guessed(self):
        # two PopPUNK names collapsing to the same sanitised form must not be matched by it
        clusters = "Taxon,Cluster\nGCA_1_1,5\nGCA_1.1,6\n"
        with tempfile.TemporaryDirectory() as d:
            rows = run(d, clusters, samples=["GCA_1.1", "GCA_1-1"])
        got = {r["sample"]: r["poppunk_cluster"] for r in rows}
        self.assertEqual(got["GCA_1.1"], "6")               # exact match wins
        self.assertEqual(got["GCA_1-1"], "")                # ambiguous: left empty

    def test_no_match_at_all_is_an_error(self):
        clusters = "Taxon,Cluster\nSomethingElse,1\n"
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(SystemExit):
                run(d, clusters)

    def test_norm(self):
        self.assertEqual(pl.norm("GCA_013323275.1"), "GCA_013323275_1")
        self.assertEqual(pl.norm("a..b--c"), "a_b_c")


if __name__ == "__main__":
    unittest.main()
