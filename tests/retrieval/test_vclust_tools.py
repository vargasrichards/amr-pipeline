"""Unit tests for bin/vclust_tools.py (offline; vclust file formats written by hand)."""
import csv, os, sys, tempfile, unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "bin"))
import vclust_tools as vt   # noqa: E402


def w(path, text):
    with open(path, "w") as fh:
        fh.write(text)
    return path


class KmerAni(unittest.TestCase):
    def test_prefilter_matrix_to_cluster_tables(self):
        d = tempfile.mkdtemp()
        fa = w(os.path.join(d, "nr.fna"), ">A\n" + "A" * 1000 + "\n>B\n" + "C" * 4000 + "\n>C\n" + "G" * 2000 + "\n")
        # lower-triangular: B lists A (column 1); C lists A and B
        fl = w(os.path.join(d, "fltr.txt"), "kmer-length: 25 fraction: 1 ,A,B,C,\nA,\nB,1:0.98,\nC,1:0.5,2:0.96,\n")
        out, ids = os.path.join(d, "ani.tsv"), os.path.join(d, "ids.tsv")
        vt.kmer_ani(fl, fa, out, ids)
        rows = {(r["query"], r["reference"]): r for r in csv.DictReader(open(out), delimiter="\t")}
        self.assertEqual(len(rows), 6)                                  # 3 pairs, both directions
        ab, ba = rows[("A", "B")], rows[("B", "A")]
        self.assertEqual((float(ab["ani"]), float(ab["qcov"]), float(ab["rcov"])), (0.98, 1.0, 0.25))
        self.assertAlmostEqual(float(ba["gani"]), 0.98 * 0.25, places=6)   # longer query: a quarter covered
        self.assertAlmostEqual(float(ab["tani"]), 0.98 * (1000 + 1000) / 5000, places=6)
        self.assertEqual(ab["len_ratio"], "0.250000")
        self.assertEqual((ab["qidx"], ab["ridx"]), ("0", "1"))
        idr = list(csv.DictReader(open(ids), delimiter="\t"))
        self.assertEqual([(r["id"], r["seq_len"]) for r in idr], [("A", "1000"), ("B", "4000"), ("C", "2000")])


class Expand(unittest.TestCase):
    def test_duplicates_join_their_retained_copy(self):
        d = tempfile.mkdtemp()
        cl = w(os.path.join(d, "raw.tsv"), "object\tcluster\nM5\t0\nM1\t0\nM2\t1\n")
        du = w(os.path.join(d, "nr.fna.duplicates.txt"), "M1 +M7 -M9\nM2 +M8\n")
        out = os.path.join(d, "out.tsv")
        vt.expand(cl, du, out)
        rows = list(csv.reader(open(out), delimiter="\t"))
        self.assertEqual(rows[0], ["object", "cluster"])
        self.assertEqual(rows[1], ["M5", "0"])                          # vclust's first object stays first
        self.assertEqual(dict(rows[1:]), {"M5": "0", "M1": "0", "M2": "1", "M7": "0", "M9": "0", "M8": "1"})

    def test_missing_duplicates_file(self):
        d = tempfile.mkdtemp()
        cl = w(os.path.join(d, "raw.tsv"), "object\tcluster\nM1\t0\n")
        out = os.path.join(d, "out.tsv")
        vt.expand(cl, os.path.join(d, "none.txt"), out)
        self.assertEqual(open(out).read(), "object\tcluster\nM1\t0\n")


if __name__ == "__main__":
    unittest.main()
