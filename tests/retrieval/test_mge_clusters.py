"""Unit tests for bin/mge_sequences.py and bin/mge_clusters.py (offline; vclust output written by hand)."""
import csv, gzip, os, sys, tempfile, unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "bin"))
import mge_clusters as mc     # noqa: E402
import mge_sequences as ms    # noqa: E402


def w(path, header, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    return path


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


EL = ["sample", "element_id", "contig", "element_class", "length", "conjugation_genes"]


class Bins(unittest.TestCase):
    def test_bins(self):
        b = mc.make_bins("5000,10000,200000")
        self.assertEqual([x[0] for x in b], ["<5 kb", "5-10 kb", "10-200 kb", ">=200 kb"])
        self.assertEqual(mc.bin_of(4999, b), "<5 kb")
        self.assertEqual(mc.bin_of(5000, b), "5-10 kb")
        self.assertEqual(mc.bin_of(250000, b), ">=200 kb")
        self.assertEqual(mc.make_bins("2500")[0][0], "<2.5 kb")


class Pipeline(unittest.TestCase):
    def setUp(self):
        self.d = d = tempfile.mkdtemp()
        for s, pl, vi in (("s1", [("c2", "A" * 3000)], [("c1|provirus_1_40000", "C" * 1500)]),
                          ("s2", [("c2", "A" * 3100), ("c5", "G" * 500)], [])):
            sd = os.path.join(d, "per_genome", s, f"{s}_summary")
            os.makedirs(sd)
            with gzip.open(os.path.join(sd, f"{s}_plasmid.fna.gz"), "wt") as fh:
                fh.writelines(f">{n} desc\n{q}\n" for n, q in pl)
            with gzip.open(os.path.join(sd, f"{s}_virus.fna.gz"), "wt") as fh:
                fh.writelines(f">{n}\n{q}\n" for n, q in vi)
        self.el = w(os.path.join(d, "el.tsv"), EL, [
            ("s1", "c2", "c2", "plasmid", 3000, "MOBP;T_virB4"), ("s1", "c1|provirus_1_40000", "c1", "provirus", 1500, ""),
            ("s2", "c2", "c2", "plasmid", 3100, ""), ("s2", "c5", "c5", "plasmid", 500, "")])
        self.gs = w(os.path.join(d, "gs.tsv"), ["sample", "status"], [("s1", "ok"), ("s2", "ok"), ("s3", "ok"), ("s4", "failed")])
        self.loc = w(os.path.join(d, "loc.tsv"), ["sample", "tool", "gene", "element_id"],
                     [("s1", "AMRFinderPlus", "tet(K)", "c2"), ("s1", "RGI", "tetK", "c2"), ("s2", "AMRFinderPlus", "blaZ", "")])

    def test_sequences_and_summary(self):
        ms.main(["--per-genome", os.path.join(self.d, "per_genome"), "--elements", self.el, "--min-length", "1000", "--outdir", self.d])
        ids = tsv(os.path.join(self.d, "mge_ids.tsv"))
        self.assertEqual([(r["sample"], r["element_id"], r["group"]) for r in ids],
                         [("s1", "c2", "plasmid"), ("s1", "c1|provirus_1_40000", "virus"), ("s2", "c2", "plasmid")])
        with open(os.path.join(self.d, "plasmid.fna")) as fh:
            self.assertEqual([l.strip() for l in fh if l.startswith(">")], [">M1", ">M3"])
        # vclust: plasmids M3 (longest) + M1 in cluster 0; viruses: no file (failed task) -> unclustered
        cl = w(os.path.join(self.d, "plasmid_clusters.tsv"), ["object", "cluster"], [("M3", 0), ("M1", 0)])
        out = os.path.join(self.d, "out")
        mc.main(["--elements", self.el, "--genomad-summary", self.gs, "--ids", os.path.join(self.d, "mge_ids.tsv"),
                 "--clusters", f"plasmid={cl}", "--locations", self.loc, "--bins", "1000,5000", "--outdir", out])
        rows = {(r["sample"], r["element_id"]): r for r in tsv(os.path.join(out, "mge_clusters.tsv"))}
        self.assertEqual(rows[("s1", "c2")]["cluster"], "PTU_00001")
        self.assertEqual(rows[("s1", "c2")]["representative"], "s2|c2")
        self.assertEqual(rows[("s1", "c2")]["amr_genes"], "tet(K)")          # AMRFinderPlus rows only
        self.assertEqual(rows[("s1", "c2")]["conjugative"], "true")
        self.assertEqual(rows[("s2", "c5")]["cluster"], "")                  # shorter than the clustering minimum
        self.assertEqual(rows[("s2", "c5")]["length_bin"], "<1 kb")
        self.assertEqual(rows[("s1", "c1|provirus_1_40000")]["cluster"], "")
        cs = tsv(os.path.join(out, "mge_cluster_summary.tsv"))
        self.assertEqual(len(cs), 1)
        self.assertEqual((cs[0]["n_elements"], cs[0]["n_genomes"], cs[0]["pct_genomes"]), ("2", "2", "66.67"))   # 3 ok genomes
        self.assertEqual((cs[0]["n_elements_amr"], cs[0]["amr_genes"]), ("1", "tet(K):1"))
        bins = {(r["element_class"], r["length_bin"]): r for r in tsv(os.path.join(out, "mge_length_bins.tsv"))}
        self.assertEqual(bins[("plasmid", "1-5 kb")]["n_clusters"], "1")
        self.assertEqual(bins[("plasmid", "1-5 kb")]["n_elements_amr"], "1")
        self.assertEqual(bins[("provirus", "1-5 kb")]["n_clusters"], "")   # virus group unclustered


if __name__ == "__main__":
    unittest.main()
