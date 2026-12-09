"""Unit tests for bin/pangwes_samples.py and bin/pangwes_pairs.py (offline, stdlib only)."""
import csv, os, subprocess, sys, tempfile, unittest

BIN = os.path.join(os.path.dirname(__file__), "..", "..", "bin")
sys.path.insert(0, BIN)
import pangwes_samples as ps   # noqa: E402


def write(path, text):
    with open(path, "w") as fh:
        fh.write(text)
    return path


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


class Samples(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.list = write(os.path.join(self.d, "assemblies.txt"),
                          "genomes/GCA_000000001.1.fna.gz\ngenomes/GCA_000000002.1.fna.gz\ngenomes/GCF_000000003.1.fna.gz\n")

    def test_order_maps_reference_index_to_list_position(self):
        # gfa_parser records are <1-based reference index>_<name>; the order may differ from the list
        h = write(os.path.join(self.d, "h.txt"), ">2_x.fna.gz\n>1_y.fna.gz\n>3_z.fna.gz\n")
        out = os.path.join(self.d, "s.tsv")
        ps.order(self.list, h, out)
        rows = read_tsv(out)
        self.assertEqual([r["sample"] for r in rows], ["GCA_000000002.1", "GCA_000000001.1", "GCF_000000003.1"])
        self.assertEqual([r["sgg_index"] for r in rows], ["0", "1", "2"])

    def test_order_rejects_count_mismatch_and_bad_headers(self):
        out = os.path.join(self.d, "s.tsv")
        with self.assertRaises(SystemExit):
            ps.order(self.list, write(os.path.join(self.d, "h1"), ">1_a\n>2_b\n"), out)
        with self.assertRaises(SystemExit):
            ps.order(self.list, write(os.path.join(self.d, "h2"), ">1_a\n>2_b\n>9_c\n"), out)
        with self.assertRaises(SystemExit):
            ps.order(self.list, write(os.path.join(self.d, "h3"), ">a\n>2_b\n>3_c\n"), out)

    def test_weights_from_lineages(self):
        out = os.path.join(self.d, "s.tsv")
        ps.order(self.list, write(os.path.join(self.d, "h"), ">1_a\n>2_b\n>3_c\n"), out)
        lin = write(os.path.join(self.d, "lin.tsv"),
                    "sample\tspecies\tpoppunk_cluster\texternal_scheme\texternal_cluster\tmode\tcluster\n"
                    "GCA_000000001.1\tGenus species\t4\tGPSC\t1\tassign\tGenus_species__GPSC1\n"
                    "GCA_000000002.1\tGenus species\t4\tGPSC\t1\tassign\tGenus_species__GPSC1\n"
                    "GCF_000000003.1\tOther species\t9\t\t\tassign\tOther__PP9\n")
        prefix = os.path.join(self.d, "w")
        ws = ps.weights(out, lin, "Genus species", prefix)
        self.assertEqual(ws, [0.5, 0.5, 1.0])     # third sample: other species -> singleton
        with open(prefix + ".weights") as fh:
            self.assertEqual(fh.read().split(), ["0.5", "0.5", "1"])
        t = read_tsv(prefix + ".sample_weights.tsv")
        self.assertEqual([r["lineage_size"] for r in t], ["2", "2", "1"])
        self.assertEqual(t[2]["lineage"], "")

    def test_weights_empty_without_lineages(self):
        out = os.path.join(self.d, "s.tsv")
        ps.order(self.list, write(os.path.join(self.d, "h"), ">1_a\n>2_b\n>3_c\n"), out)
        prefix = os.path.join(self.d, "w")
        self.assertEqual(ps.weights(out, write(os.path.join(self.d, "e.tsv"), ""), "Genus species", prefix), [])
        self.assertEqual(os.path.getsize(prefix + ".weights"), 0)   # SpydrPick then reweights itself


class Pairs(unittest.TestCase):
    def test_filters_top_n_and_sequences(self):
        d = tempfile.mkdtemp()
        # POS1 POS2 MEAN ARACNE MI COUNT VAR MIN MAX MEDIAN
        ud = write(os.path.join(d, "s.ud_0_based"),
                   "0 1 30000 1 0.90 10 100 29990 30010 30000\n"     # passes
                   "1 2 -1 1 0.95 0 -1 -1 -1 -1\n"                   # disconnected
                   "2 3 500 0 0.80 1 0 500 500 500\n"                # too few genome graphs
                   "0 3 100 1 0.70 10 40000 1 900 50\n"              # rsd 2 > 1
                   "1 3 1000 0 0.60 10 0 1000 1000 1000\n"           # passes, within LD
                   "0 2 5000 1 0.50 10 0 5000 5000 5000\n")          # passes, cut by --max-pairs
        un = write(os.path.join(d, "s.unitigs"), "0 AAAA\n1 CCCC\n2 GGGG\n3 TTTT\n")
        out = os.path.join(d, "p.gwes_pairs.tsv")
        subprocess.run([sys.executable, os.path.join(BIN, "pangwes_pairs.py"), "--ud", ud, "--unitigs", un,
                        "--n-sgg", "20", "--min-count", "2", "--max-pairs", "2", "--ld-distance", "20000",
                        "--species", "Genus species", "--out", out], check=True, capture_output=True)
        rows = read_tsv(out)
        self.assertEqual([(r["unitig1"], r["unitig2"]) for r in rows], [("0", "1"), ("1", "3")])
        self.assertEqual([r["beyond_ld"] for r in rows], ["true", "false"])
        self.assertEqual([r["aracne"] for r in rows], ["true", "false"])
        self.assertEqual((rows[0]["unitig1_seq"], rows[0]["unitig2_seq"]), ("AAAA", "CCCC"))
        self.assertEqual(rows[0]["connected_frac"], "0.5000")


if __name__ == "__main__":
    unittest.main()
