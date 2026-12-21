"""Batch archives: the annotation tasks write one tar per batch instead of one file (or folder) per genome.

The collation scripts must give byte-identical tables whether the per-genome results are loose files or members of
batch archives.  Uses the committed example outputs in tests/data/annotation_example (3 genomes).

Run:  python -m unittest discover -s tests/retrieval -p 'test_*.py'
"""
import filecmp
import io
import json
import os
import shutil
import sys
import tarfile
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(ROOT, "bin"))
import amrlib as L                    # noqa: E402
import collate_amrfinder as ca        # noqa: E402
import collate_rgi as cr              # noqa: E402
import collate_genomad as cg          # noqa: E402
import collate_spn_pbp as cp          # noqa: E402
import mge_sequences as ms            # noqa: E402
import run_amrrules as ra             # noqa: E402

EX = os.path.join(ROOT, "tests", "data", "annotation_example")
ASSETS = os.path.join(ROOT, "assets")
SAMPLES = os.path.join(EX, "qc", "qc_pass.tsv")


def pack(src_dir, dest_dir, batches, prefix):
    """Pack the entries of src_dir into len(batches) tar files the way the Nextflow tasks do (tar -C src entries)."""
    os.makedirs(dest_dir, exist_ok=True)
    for i, names in enumerate(batches):
        with tarfile.open(os.path.join(dest_dir, f"{prefix}_Streptococcus_pneumoniae_b{i:05d}.tar"), "w") as tf:
            for n in names:
                tf.add(os.path.join(src_dir, n), arcname=n)


def split(names):
    """Two batches: first genome alone, the rest together (archive boundaries must not matter)."""
    names = sorted(names)
    return [names[:1], names[1:]]


class ArchiveReading(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()

    def tearDown(self):
        L.close_archives()
        shutil.rmtree(self.d)

    def test_list_files_and_open_members(self):
        src = os.path.join(EX, "amrfinder", "per_genome")
        dst = os.path.join(self.d, "arch")
        pack(src, dst, split(os.listdir(src)), "amrfinder")
        plain = L.list_files(src, (".amrfinder.tsv",))
        arch = L.list_files(dst, (".amrfinder.tsv",))
        self.assertEqual(len(arch), len(plain))
        self.assertTrue(all(L.is_member(x) for x in arch))
        self.assertEqual([L.sample_from_path(x, (".amrfinder.tsv",)) for x in arch],
                         [L.sample_from_path(x, (".amrfinder.tsv",)) for x in plain])
        for p, a in zip(plain, arch):
            self.assertEqual(L.read_tsv(p), L.read_tsv(a))
        # a gzipped member is decompressed by open_text
        gz = os.path.join(EX, "rgi", "per_genome")
        pack(gz, os.path.join(self.d, "rgi"), [sorted(os.listdir(gz))], "rgi")
        m = L.list_files(os.path.join(self.d, "rgi"), (".rgi.txt.gz",))[0]
        self.assertEqual(L.read_tsv(m), L.read_tsv(os.path.join(gz, os.path.basename(m.split(L.MEMBER_SEP)[1]))))

    def test_empty_archive(self):
        os.makedirs(os.path.join(self.d, "e"))
        with tarfile.open(os.path.join(self.d, "e", "x_b00000.tar"), "w"):
            pass
        self.assertEqual(L.list_files(os.path.join(self.d, "e"), (".tsv",)), [])
        self.assertEqual(L.list_tree(os.path.join(self.d, "e")), [])

    def test_list_tree_matches_folders(self):
        src = os.path.join(EX, "genomad", "per_genome")
        dst = os.path.join(self.d, "g")
        pack(src, dst, split(os.listdir(src)), "genomad")
        self.assertEqual([r for r, _ in L.list_tree(src)], [r for r, _ in L.list_tree(dst)])


class CollationIsUnchanged(unittest.TestCase):
    """Same tables from loose per-genome files and from batch archives."""

    def setUp(self):
        self.d = tempfile.mkdtemp()

    def tearDown(self):
        L.close_archives()
        shutil.rmtree(self.d)

    def run_both(self, tool, run, outputs):
        src = os.path.join(EX, tool, "per_genome")
        arch = os.path.join(self.d, tool + "_arch")
        pack(src, arch, split(os.listdir(src)), tool)
        o1, o2 = os.path.join(self.d, tool + "_o1"), os.path.join(self.d, tool + "_o2")
        run(src, o1)
        run(arch, o2)
        for f in outputs:
            self.assertTrue(filecmp.cmp(os.path.join(o1, f), os.path.join(o2, f), shallow=False), f)
        return o2

    def test_amrfinder(self):
        def run(per, out):
            ca.main(["--per-genome", per, "--samples", SAMPLES,
                     "--organism", os.path.join(EX, "amrfinder", "organism_used.tsv"),
                     "--class-map", os.path.join(ASSETS, "drug_class_map.tsv"),
                     "--aliases", os.path.join(ASSETS, "gene_aliases.tsv"),
                     "--intrinsic", os.path.join(ASSETS, "intrinsic_genes.tsv"), "--outdir", out])
        o = self.run_both("amrfinder", run, ["amrfinder_hits.tsv", "amrfinder_presence.tsv",
                                             "amrfinder_class_presence.tsv", "amrfinder_genome_summary.tsv"])
        self.assertGreater(len(L.read_tsv(os.path.join(o, "amrfinder_hits.tsv"))), 0)

    def test_rgi(self):
        def run(per, out):
            cr.main(["--per-genome", per, "--samples", SAMPLES, "--species", "Streptococcus pneumoniae",
                     "--class-map", os.path.join(ASSETS, "drug_class_map.tsv"),
                     "--aliases", os.path.join(ASSETS, "gene_aliases.tsv"),
                     "--intrinsic", os.path.join(ASSETS, "intrinsic_genes.tsv"), "--outdir", out])
        o = self.run_both("rgi", run, ["rgi_hits.tsv", "rgi_presence.tsv", "rgi_class_presence.tsv",
                                       "rgi_genome_summary.tsv"])
        self.assertGreater(len(L.read_tsv(os.path.join(o, "rgi_hits.tsv"))), 0)

    def test_genomad_and_mge_sequences(self):
        def run(per, out):
            cg.main(["--per-genome", per, "--samples", SAMPLES, "--outdir", out])
            ms.main(["--per-genome", per, "--elements", os.path.join(out, "genomad_elements.tsv"),
                     "--min-length", "1000", "--outdir", out])
        o = self.run_both("genomad", run, ["genomad_elements.tsv", "genomad_genome_summary.tsv",
                                           "plasmid.fna", "virus.fna", "mge_ids.tsv"])
        self.assertGreater(len(L.read_tsv(os.path.join(o, "genomad_elements.tsv"))), 0)
        self.assertGreater(len(L.read_tsv(os.path.join(o, "mge_ids.tsv"))), 0)

    def test_amrrules_concat(self):
        src = os.path.join(self.d, "loose")               # AMRrules needs --name and --print_node columns
        os.makedirs(src)
        for s, gene in (("GCA_1.1", "ermB"), ("GCA_2.1", ""), ("GCA_3.1", "tetM")):
            with open(os.path.join(src, s + ".amrfinder.tsv"), "w") as fh:
                fh.write("Name\tElement symbol\tHierarchy node\n" + (f"{s}\t{gene}\t{gene}\n" if gene else ""))
        arch = os.path.join(self.d, "a")
        pack(src, arch, split(os.listdir(src)), "amrfinder")
        h1, s1 = ra.concat_inputs(src, os.path.join(self.d, "c1.tsv"))
        h2, s2 = ra.concat_inputs(arch, os.path.join(self.d, "c2.tsv"))
        self.assertEqual((h1, s1), (h2, s2))
        self.assertEqual(s2, ["GCA_1.1", "GCA_2.1", "GCA_3.1"])
        self.assertTrue(filecmp.cmp(os.path.join(self.d, "c1.tsv"), os.path.join(self.d, "c2.tsv"), shallow=False))

    def test_spn_pbp(self):
        rec = {"pbp1a": "13", "penMic": "0.25", "penMeningitis": "R", "penNonMeningitis": "S"}
        loose = os.path.join(self.d, "json")
        os.makedirs(loose)
        for s in ("GCA_1.1", "GCA_2.1"):
            with open(os.path.join(loose, s + ".pbp.json"), "w") as fh:
                json.dump(rec, fh)
        arch = os.path.join(self.d, "jarch")
        pack(loose, arch, [["GCA_1.1.pbp.json"], ["GCA_2.1.pbp.json"]], "spn_pbp")
        o1, o2 = os.path.join(self.d, "p1"), os.path.join(self.d, "p2")
        cp.main(["--json", loose, "--outdir", o1])
        cp.main(["--json", arch, "--outdir", o2])
        for f in ("spn_pbp_predictions.tsv", "spn_pbp_calls.tsv"):
            self.assertTrue(filecmp.cmp(os.path.join(o1, f), os.path.join(o2, f), shallow=False), f)
        self.assertEqual(len(L.read_tsv(os.path.join(o2, "spn_pbp_predictions.tsv"))), 2)


if __name__ == "__main__":
    unittest.main()
