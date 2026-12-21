"""AllTheBacteria source (bin/atb_genomes.py and its use in bin/discover_assemblies.py); no network.

Run:  python -m unittest discover -s tests/retrieval -p 'test_*.py'
"""
import csv
import functools
import gzip
import http.server
import os
import shutil
import sys
import tempfile
import threading
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "bin"))
import atb_genomes as atb            # noqa: E402
import discover_assemblies as da     # noqa: E402
import fetch_genomes as fg           # noqa: E402


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


class Normalise(unittest.TestCase):
    def test_gtdb_species(self):
        self.assertEqual(atb.gtdb_species("Enterococcus_B faecium"), "Enterococcus faecium")
        self.assertEqual(atb.gtdb_species("Campylobacter_D jejuni_A"), "Campylobacter jejuni")
        self.assertEqual(atb.gtdb_species("Streptococcus pneumoniae"), "Streptococcus pneumoniae")
        self.assertEqual(atb.gtdb_species("unknown"), "")

    def test_rows(self):
        rows = atb.normalise_rows(atb.stub_rows() + atb.stub_rows())        # duplicates collapse
        self.assertEqual(len(rows), 4)
        r = {x["sample"]: x for x in rows}["SAMEA90000001"]
        self.assertEqual((r["gc_percent"], r["url"][-20:], r["n_contigs"], r["checkm_completeness"]),
                         ("39.70", "/SAMEA90000001.fa.gz", "35", "99.6"))
        self.assertEqual(atb.normalise_rows([{"sample_accession": "NA"}]), [])
        self.assertEqual(atb.parse_year("2004-05"), "2004")
        self.assertEqual(atb.parse_year("2004/2005"), "")


class Discovery(unittest.TestCase):
    def run_stub(self, *extra):
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d)
        da.main(["--stub", "--outdir", d, "--sources", "ncbi,bvbrc,atb"] + list(extra))
        return d, {r["accession"]: r for r in read(os.path.join(d, "candidates.tsv"))}

    def test_atb_candidates_are_drafts_left_out_by_default(self):
        d, c = self.run_stub()
        self.assertEqual(c["SAMEA90000001"]["sources"], "atb")
        self.assertEqual((c["SAMEA90000001"]["assembly_level"], c["SAMEA90000001"]["tier"]), ("Contig", "high"))
        self.assertEqual(c["SAMEA90000001"]["checkm_source"], "atb")
        self.assertEqual(c["SAMEA90000001"]["collection_year"], "2004")
        self.assertEqual(read(os.path.join(d, "selected_atb.tsv")), [])       # default levels: closed genomes only

    def test_atb_selected_with_contig_level(self):
        d, c = self.run_stub("--assembly-levels", "complete,chromosome,contig")
        sel = read(os.path.join(d, "selected_atb.tsv"))
        self.assertEqual([r["sample"] for r in sel], ["SAMEA90000001", "SAMEA90000002"])
        self.assertTrue(sel[0]["url"].endswith("/SAMEA90000001.fa.gz"))
        with open(os.path.join(d, "selected_accessions.txt")) as fh:
            ncbi = fh.read().split()
        self.assertFalse(any(x.startswith("SAM") for x in ncbi))             # ATB never goes to NCBI resolve
        # the isolate that NCBI also has keeps the NCBI assembly
        self.assertEqual(c["SAMN9900000001"]["duplicate_of"], "GCF_900000001.1")
        self.assertIn("duplicate_biosample", c["SAMN9900000001"]["tier_reason"])
        # below CheckM thresholds and not in ATB's HQ set
        self.assertEqual(c["SAMEA90000003"]["tier"], "low")
        self.assertIn("atb_not_hq", c["SAMEA90000003"]["tier_reason"])
        with open(os.path.join(d, "discover_summary.txt")) as fh:
            self.assertIn("atb", fh.read().split("tier x source")[1].splitlines()[0])

    def test_atb_only(self):
        d, c = self.run_stub("--sources", "atb", "--assembly-levels", "contig")
        self.assertTrue(all(r["sources"] == "atb" for r in c.values()))
        self.assertEqual(len(read(os.path.join(d, "selected_atb.tsv"))), 3)   # incl. SAMN9900000001: no NCBI copy
        with open(os.path.join(d, "selected_accessions.txt")) as fh:
            self.assertEqual(fh.read(), "")

    def test_ncbi_preferred_over_atb(self):
        n = dict(accession="GCA_000000001.1", sources="ncbi", tier="high", assembly_status="current",
                 assembly_level="Contig", checkm_completeness="99", checkm_contamination="1")
        a = dict(accession="SAMN1", sources="atb", tier="high", assembly_status="", assembly_level="Contig",
                 checkm_completeness="99.9", checkm_contamination="0.1")
        self.assertLess(da.representative_key(n), da.representative_key(a))
        self.assertEqual(da.is_eligible(a, ["high"]), "")                     # an ATB assembly is live


class Download(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.d)
        srv = os.path.join(self.d, "srv")
        os.makedirs(srv)
        with gzip.open(os.path.join(srv, "SAMEA1.fa.gz"), "wt") as fh:
            fh.write(">c1\nACGT\n")
        with open(os.path.join(srv, "SAMEA2.fa.gz"), "wb") as fh:
            fh.write(b"not gzip")
        class Quiet(http.server.SimpleHTTPRequestHandler):
            def log_message(self, *a):
                pass
        self.httpd = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=srv))
        threading.Thread(target=self.httpd.serve_forever, daemon=True).start()
        self.addCleanup(self.httpd.server_close)
        self.addCleanup(self.httpd.shutdown)
        sleep, atb.time.sleep = atb.time.sleep, lambda s: None             # no back-off waits in the test
        self.addCleanup(setattr, atb.time, "sleep", sleep)
        self.base = f"http://127.0.0.1:{self.httpd.server_address[1]}/"

    def test_download_manifest_and_metadata(self):
        os.environ["no_proxy"] = os.environ["NO_PROXY"] = "127.0.0.1,localhost"
        table = os.path.join(self.d, "atb_genomes.tsv")
        atb.write_tsv(table, atb.OUT_COLS, [
            dict(sample="SAMEA1", url=self.base + "SAMEA1.fa.gz", sylph_species="Streptococcus pneumoniae",
                 species="Streptococcus pneumoniae", mlst_scheme="spneumoniae", mlst_st="217", country="Malawi",
                 collection_date="2019-03"),
            dict(sample="SAMEA2", url=self.base + "SAMEA2.fa.gz"),
            dict(sample="SAMEA3", url=self.base + "missing.fa.gz")])
        sel = os.path.join(self.d, "selected_atb.tsv")
        atb.write_tsv(sel, ["sample", "url"], [dict(sample=s, url=self.base + f) for s, f in
                                               (("SAMEA1", "SAMEA1.fa.gz"), ("SAMEA2", "SAMEA2.fa.gz"),
                                                ("SAMEA3", "missing.fa.gz"))])
        store = os.path.join(self.d, "store")
        atb.main(["download", "--selected", sel, "--table", table, "--store", store, "--outdir", self.d])
        man = {r["requested"]: r for r in read(os.path.join(self.d, "atb_manifest.tsv"))}
        self.assertEqual(list(man["SAMEA1"].keys()), atb.MANIFEST_COLS)
        self.assertTrue(man["SAMEA1"]["fna_path"].endswith("store/genomes/SAMEA1.fna.gz"))
        self.assertTrue(atb.valid_gzip(man["SAMEA1"]["fna_path"]))
        self.assertEqual(man["SAMEA2"]["fna_path"], "")                      # corrupt file is not kept
        self.assertEqual(man["SAMEA3"]["download_error"], "HTTP 404")
        self.assertFalse(os.path.exists(os.path.join(store, "genomes", "SAMEA2.fna.gz")))
        meta = read(os.path.join(self.d, "atb_metadata.tsv"))
        self.assertEqual(list(meta[0].keys()), fg.META_COLS)                 # same header as metadata.tsv
        m = {r["requested"]: r for r in meta}["SAMEA1"]
        self.assertEqual((m["collection_year"], m["country"], m["mlst"], m["metadata_sources"]),
                         ("2019", "Malawi", "MLST.spneumoniae.217", "atb"))
        # a second run keeps the valid file
        atb.main(["download", "--selected", sel, "--table", table, "--store", store, "--outdir", self.d])
        with open(os.path.join(self.d, "atb_download_summary.txt")) as fh:
            self.assertIn("present\t1", fh.read())


if __name__ == "__main__":
    unittest.main()
