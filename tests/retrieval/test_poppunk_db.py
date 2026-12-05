"""Unit tests for bin/poppunk_db_catalogue.py and bin/provision_poppunk_db.py (offline: file:// archives)."""
import csv, io, json, os, sys, tarfile, tempfile, unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "bin"))
import poppunk_db_catalogue as pc   # noqa: E402
import provision_poppunk_db as pp   # noqa: E402

REPO = os.path.join(os.path.dirname(__file__), "..", "..")
PAGE = """<table><tr><th>Species</th></tr>
<tr><td><i>Klebsiella pneumoniae</i></td><td>v3</td><td>1361</td><td><a href=https://x/paper>Paper</a></td>
<td><a href=https://ftp.ebi.ac.uk/pub/databases/pp_dbs/K_v3_refs.tar.bz2>Download</a></td>
<td><a href=https://ftp.ebi.ac.uk/pub/databases/pp_dbs/K_v3_full.tar.bz2>Download</a></td><td></td></tr>
<tr><td><i>Streptococcus pneumoniae</i></td><td>v11</td><td>45035</td><td>Website</td><td>NA</td>
<td><a href=https://gps-project.cog.sanger.ac.uk/GPS_v11.tar.gz>Download</a></td>
<td><a href=https://gps-project.cog.sanger.ac.uk/GPS_v11_external_clusters.csv>GPSC</a></td></tr>
<tr><td><i>Mycobacterium tuberculosis</i></td><td>v1</td><td>13170</td><td></td>
<td><a href=https://h/M_refs.tar.bz2>Download</a></td><td><a href=https://h/M_full.tar.bz2>Download</a></td><td>Lineage</td></tr>
</table>"""


def make_archive(path, layout, prefix="DB_v1_refs"):
    """layout: 'top' (files at archive root), 'folder' (prefix/), 'deep' (home/u/work/<other name>/)."""
    names = [f"{prefix}.h5", f"{prefix}_fit.npz", f"{prefix}_fit.pkl", f"{prefix}.refs", f"{prefix}_clusters.csv"]
    base = {"top": "", "folder": f"{prefix}/", "deep": "home/u/work/renamed_dir/"}[layout]
    mode = "w:gz" if path.endswith(".gz") else "w:bz2"
    with tarfile.open(path, mode) as tf:
        for n in names:
            data = b"x" * 10
            ti = tarfile.TarInfo(base + n)
            ti.size = len(data)
            tf.addfile(ti, io.BytesIO(data))


class Catalogue(unittest.TestCase):
    def test_parse_flavours_and_external(self):
        rows = pc.parse(PAGE)
        got = {(r["species_key"], r["flavour"]) for r in rows}
        self.assertEqual(got, {("Klebsiella_pneumoniae", "refs"), ("Klebsiella_pneumoniae", "full"),
                               ("Streptococcus_pneumoniae", "full"), ("Mycobacterium_tuberculosis", "refs"),
                               ("Mycobacterium_tuberculosis", "full")})
        spn = [r for r in rows if r["species_key"] == "Streptococcus_pneumoniae"][0]
        self.assertTrue(spn["external_clusters_url"].endswith("GPS_v11_external_clusters.csv"))
        mtb = [r for r in rows if r["species_key"] == "Mycobacterium_tuberculosis"][0]
        self.assertEqual(mtb["external_clusters_url"], "")
        self.assertIn("Lineage", mtb["external_clusters_note"])

    def test_committed_catalogue(self):
        rows = list(csv.DictReader(open(os.path.join(REPO, "assets", "poppunk_db_catalogue.tsv")), delimiter="\t"))
        self.assertEqual(list(rows[0]), pc.COLS)
        spn = pp.choose(rows, "Streptococcus pneumoniae")
        self.assertIsNotNone(spn)
        self.assertEqual(spn["flavour"], "full")            # GPS: only an all-genomes database is published
        self.assertTrue(spn["external_clusters_url"])
        self.assertEqual(pp.choose(rows, "Klebsiella pneumoniae")["flavour"], "refs")


class Choose(unittest.TestCase):
    rows = [dict(species_key="A_b", version="v1", flavour="refs", status="200"),
            dict(species_key="A_b", version="v1", flavour="full", status="200"),
            dict(species_key="A_b", version="vX", flavour="full", status="200"),
            dict(species_key="C_d", version="v2", flavour="refs", status="404")]

    def test_preference_and_fallback(self):
        self.assertEqual(pp.choose(self.rows, "A b")["flavour"], "refs")
        self.assertEqual(pp.choose(self.rows, "A b", "full")["version"], "v1")
        self.assertEqual(pp.choose(self.rows, "A b", "refs", "vX")["flavour"], "full")
        self.assertIsNone(pp.choose(self.rows, "C d"))       # dead link
        self.assertIsNone(pp.choose(self.rows, "E f"))


class Provision(unittest.TestCase):
    def run_layout(self, layout, ext):
        with tempfile.TemporaryDirectory() as d:
            arc = os.path.join(d, "DB_v1_refs.tar.bz2")
            make_archive(arc, layout)
            ext_url = ""
            if ext:
                open(os.path.join(d, "ext.csv"), "w").write("sample,GPSC\ns1,1\n")
                ext_url = "file://" + os.path.join(d, "ext.csv")
            cat = os.path.join(d, "cat.tsv")
            with open(cat, "w", newline="") as fh:
                w = csv.DictWriter(fh, pc.COLS, delimiter="\t", lineterminator="\n")
                w.writeheader()
                w.writerow(dict(species="Test sp", species_key="Test_sp", version="v1", n_isolates="5", flavour="refs",
                                url="file://" + arc, size_bytes="", last_modified="", external_clusters_url=ext_url,
                                external_clusters_note="", status="200"))
            dest = os.path.join(d, "dest")
            self.assertEqual(pp.main(["--species", "Test sp", "--dest", dest, "--catalogue", cat, "--keep-archive"]), 0)
            meta = json.load(open(os.path.join(dest, "poppunk_db.json")))
            self.assertEqual(meta["db_dir"], "DB_v1_refs")
            self.assertTrue(os.path.exists(os.path.join(dest, "DB_v1_refs", "DB_v1_refs.h5")))
            self.assertFalse(os.path.exists(os.path.join(dest, ".unpack")))
            self.assertEqual(os.path.getsize(os.path.join(dest, "external_clusters.csv")) > 0, ext)
            # second call is a no-op
            self.assertEqual(pp.main(["--species", "Test sp", "--dest", dest, "--catalogue", cat]), 0)
            self.assertEqual(pp.main(["--species", "Other sp", "--dest", dest, "--catalogue", cat]), 2)

    def test_top_level_files(self):
        self.run_layout("top", False)

    def test_single_folder_with_external(self):
        self.run_layout("folder", True)

    def test_deep_renamed_folder(self):
        self.run_layout("deep", False)


if __name__ == "__main__":
    unittest.main()
