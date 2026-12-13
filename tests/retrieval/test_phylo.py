"""Unit tests for bin/phylo_subsample.py and bin/collate_tsv.py (no network, no tools).

Run:  python -m unittest discover -s tests/retrieval -p 'test_phylo*.py'
"""
import os, random, sys, tempfile, unittest
from collections import Counter

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "bin"))
import phylo_subsample as ps  # noqa: E402
import collate_tsv as ct      # noqa: E402


def members(cluster, n, ref=0, start=0):
    return [dict(sample="S%s_%04d" % (cluster, i), cluster=cluster, is_reference="1" if i == ref else "0")
            for i in range(start, start + n)]


class TestSubsample(unittest.TestCase):
    def test_small_clusters_are_skipped_and_large_ones_capped(self):
        rows = members("A", 40) + members("B", 5) + members("C", 12)
        kept, summ = ps.subsample(rows, max_size=10, min_size=10, seed=1)
        by = {s["cluster"]: s for s in summ}
        self.assertEqual(by["B"]["status"], "skipped_n<10")
        self.assertEqual((by["A"]["n_total"], by["A"]["n_used"], by["A"]["subsampled"]), (40, 10, "yes"))
        self.assertEqual((by["C"]["n_total"], by["C"]["n_used"], by["C"]["subsampled"]), (12, 10, "yes"))
        self.assertEqual(Counter(k["cluster"] for k in kept), {"A": 10, "C": 10})
        self.assertNotIn("B", {k["cluster"] for k in kept})

    def test_reference_is_always_kept_and_flagged_once(self):
        rows = members("A", 50, ref=37)
        kept, summ = ps.subsample(rows, max_size=5, min_size=2, seed=7)
        refs = [k["sample"] for k in kept if k["is_reference"] == 1]
        self.assertEqual(refs, ["SA_0037"])
        self.assertEqual(summ[0]["reference"], "SA_0037")

    def test_seeded_and_cluster_independent(self):
        a, _ = ps.subsample(members("A", 30) + members("B", 30), max_size=5, min_size=2, seed=3)
        b, _ = ps.subsample(members("A", 30) + members("B", 30), max_size=5, min_size=2, seed=3)
        c, _ = ps.subsample(members("A", 30) + members("B", 30), max_size=5, min_size=2, seed=4)
        d, _ = ps.subsample(members("A", 30), max_size=5, min_size=2, seed=3)          # B removed
        pick = lambda k, cl: sorted(x["sample"] for x in k if x["cluster"] == cl)
        self.assertEqual(pick(a, "A"), pick(b, "A"))
        self.assertNotEqual(pick(a, "A"), pick(c, "A"))
        self.assertEqual(pick(a, "A"), pick(d, "A"))      # one cluster's draw does not depend on the others

    def test_no_subsampling_when_below_the_cap(self):
        rows = members("A", 12)
        kept, summ = ps.subsample(rows, max_size=50, min_size=10, seed=1)
        self.assertEqual(len(kept), 12)
        self.assertEqual(summ[0]["subsampled"], "no")

    def test_by_project_spreads_the_slots(self):
        rows = members("A", 100)
        projects = {r["sample"]: ("BIG" if i < 90 else "SMALL%d" % i) for i, r in enumerate(rows)}
        kept, summ = ps.subsample(rows, max_size=11, min_size=2, seed=5, projects=projects)
        got = Counter(projects[k["sample"]] for k in kept)
        self.assertEqual(sum(got.values()), 11)
        self.assertLessEqual(got["BIG"], 2)                    # 11 slots over 11 projects: BIG cannot dominate
        self.assertEqual(summ[0]["n_projects"], len(got))
        plain, _ = ps.subsample(rows, max_size=11, min_size=2, seed=5)
        self.assertGreater(Counter(projects[k["sample"]] for k in plain)["BIG"], got["BIG"])

    def test_balanced_sample_is_water_filling(self):
        groups = {"a": 1, "b": 2, "c": 100}
        members_ = [("%s%d" % (g, i)) for g, n in groups.items() for i in range(n)]
        proj = {m: m[0] for m in members_}
        out = ps.balanced_sample(members_, proj, 9, random.Random(1))
        got = Counter(m[0] for m in out)
        self.assertEqual(sum(got.values()), 9)
        self.assertEqual((got["a"], got["b"]), (1, 2))         # small groups kept whole
        self.assertEqual(got["c"], 6)
        self.assertEqual(ps.balanced_sample(members_, proj, 500, random.Random(1)), sorted(members_))

    def test_cli_writes_both_tables(self):
        with tempfile.TemporaryDirectory() as d:
            mp = os.path.join(d, "membership.csv")
            with open(mp, "w") as fh:
                fh.write("sample,cluster,is_reference\n")
                for r in members("A", 20) + members("B", 3):
                    fh.write("%s,%s,%s\n" % (r["sample"], r["cluster"], r["is_reference"]))
            cwd = os.getcwd()
            try:
                os.chdir(d)
                ps.main(["--membership", mp, "--max-size", "6", "--min-size", "5", "--seed", "2"])
                with open("phylo_membership.csv") as fh:
                    lines = fh.read().splitlines()
                with open("phylo_clusters.tsv") as fh:
                    summ = fh.read().splitlines()
            finally:
                os.chdir(cwd)
        self.assertEqual(lines[0], "sample,cluster,is_reference")
        self.assertEqual(len(lines) - 1, 6)                     # only cluster A, capped at 6
        self.assertEqual(summ[0].split("\t"),
                         ["cluster", "n_total", "n_used", "subsampled", "reference", "n_projects", "status"])


class TestCollate(unittest.TestCase):
    def test_union_of_columns_and_row_order(self):
        with tempfile.TemporaryDirectory() as d:
            p1, p2, p3 = (os.path.join(d, f) for f in ("a.tsv", "b.tsv", "c.tsv"))
            for path, text in ((p1, "cluster\tdrug\nA\tpen\n"), (p2, "cluster\tdrug\tgains\nB\tery\t3\n"),
                               (p3, "cluster\tdrug\tgains\n")):      # p3: header only
                with open(path, "w") as fh:
                    fh.write(text)
            cols, rows = ct.collate([p1, p2, p3])
            self.assertEqual(cols, ["cluster", "drug", "gains"])
            self.assertEqual([r["cluster"] for r in rows], ["A", "B"])
            out = os.path.join(d, "m.tsv")
            ct.main(["--out", out, p1, p2, p3])
            with open(out) as fh:
                lines = fh.read().splitlines()
        self.assertEqual(lines, ["cluster\tdrug\tgains", "A\tpen\t", "B\tery\t3"])

    def test_no_input_still_writes_a_header(self):
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "m.tsv")
            ct.main(["--out", out])
            with open(out) as fh:
                self.assertEqual(fh.read(), "cluster\n")


if __name__ == "__main__":
    unittest.main()
