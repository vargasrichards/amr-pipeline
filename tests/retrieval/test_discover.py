"""Unit tests for the pure functions of bin/discover_assemblies.py (no network).

Run:  python -m pytest tests/retrieval -q      (or: python -m unittest discover -s tests/retrieval)
"""
import os, sys, unittest
from collections import Counter

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "bin"))
import discover_assemblies as da  # noqa: E402


def ncbi(acc, paired="", status="current", pstatus="current", level="Contig", comp="99", cont="0.5",
         ctg="50", n50="80000", org="Streptococcus pneumoniae TIGR4", ani="OK", atyp="false", mag="false",
         found="taxon"):
    """Minimal flattened NCBI report row."""
    r = {c: "" for c in da.NCBI_REPORT_COLS}
    r.update(accession=acc, found_via=found, ncbi_paired_accession=paired, ncbi_assembly_status=status,
             ncbi_paired_status=pstatus if paired else "", ncbi_assembly_level=level, ncbi_checkm_completeness=comp,
             ncbi_checkm_contamination=cont, ncbi_contigs=ctg, ncbi_contig_n50=n50, ncbi_organism=org,
             ncbi_ani_status=ani, ncbi_atypical=atyp, ncbi_is_mag=mag, ncbi_total_length="2100000",
             ncbi_gc_from_counts="39.71", ncbi_tax_id="1313")
    return r


def bv(acc, gid="1313.1", status="WGS", quality="Good", length="2100000", comp="97", cont="1", species="Streptococcus pneumoniae"):
    """Minimal BV-BRC genome record."""
    return dict(assembly_accession=acc, genome_id=gid, genome_name=species + " X", species=species,
                genome_quality=quality, genome_status=status, contigs="60", contig_n50="50000",
                genome_length=length, gc_content="39.6", checkm_completeness=comp, checkm_contamination=cont,
                taxon_id="1313")


class SpeciesNormalisation(unittest.TestCase):
    def test_binomial(self):
        cases = {
            "Streptococcus pneumoniae TIGR4": "Streptococcus pneumoniae",
            "Salmonella enterica subsp. enterica serovar Typhi": "Salmonella enterica",
            "[Clostridium] scindens ATCC 35704": "Clostridium scindens",
            "Candidatus Liberibacter asiaticus str. psy62": "Candidatus Liberibacter asiaticus",
            "Streptococcus sp. 'group B'": "Streptococcus sp.",
            "Escherichia": "Escherichia",
            "": "",
            "  Klebsiella   pneumoniae  ": "Klebsiella pneumoniae",
        }
        for raw, want in cases.items():
            self.assertEqual(da.normalise_species(raw), want, raw)

    def test_same_species_case_insensitive(self):
        self.assertTrue(da.same_species("streptococcus PNEUMONIAE R6", "Streptococcus pneumoniae"))
        self.assertFalse(da.same_species("Streptococcus pseudopneumoniae", "Streptococcus pneumoniae"))

    def test_species_key(self):
        self.assertEqual(da.species_key("Streptococcus pneumoniae"), "Streptococcus_pneumoniae")
        self.assertEqual(da.species_key("Candidatus Foo bar-baz."), "Candidatus_Foo_bar_baz")
        self.assertEqual(da.species_key(""), "unknown")

    def test_fmt_num(self):
        self.assertEqual(da.fmt_num(119.6, 0), "120")
        self.assertEqual(da.fmt_num(2100000.0, 0), "2100000")
        self.assertEqual(da.fmt_num(39.7100, 3), "39.71")
        self.assertEqual(da.fmt_num(None), "")

    def test_acc_parts(self):
        self.assertEqual(da.acc_parts("GCF_000221985.2"), ("GCF", "000221985", 2))
        self.assertEqual(da.acc_parts(" gca_000221985.1 "), ("GCA", "000221985", 1))
        self.assertIsNone(da.acc_parts("1313.9"))


class Tiers(unittest.TestCase):
    T = "Streptococcus pneumoniae"

    def tier(self, **kw):
        c = dict(atypical="false", is_mag="false", ani_status="OK", species=self.T, assembly_level="Contig",
                 checkm_completeness="99", checkm_contamination="0.5", n_contigs="50", contig_n50="80000")
        c.update(kw)
        return da.assign_tier(c, self.T)

    def test_exclusions_win_over_everything(self):
        self.assertEqual(self.tier(atypical="true", assembly_level="Complete Genome"), ("excluded", ["atypical"]))
        self.assertEqual(self.tier(is_mag="true")[0], "excluded")
        self.assertEqual(self.tier(ani_status="Failed")[1], ["ani_failed"])
        self.assertEqual(self.tier(species="Streptococcus mitis")[1], ["species_mismatch"])
        self.assertEqual(self.tier(atypical="true", is_mag="true")[1], ["atypical", "mag"])

    def test_allow_atypical(self):
        c = dict(atypical="true", is_mag="false", ani_status="OK", species=self.T, assembly_level="Contig",
                 checkm_completeness="99", checkm_contamination="0.5", n_contigs="50", contig_n50="80000")
        self.assertEqual(da.assign_tier(c, self.T, {"allow_atypical": True})[0], "high")

    def test_inconclusive_ani_is_not_excluded(self):
        self.assertEqual(self.tier(ani_status="Inconclusive")[0], "high")

    def test_high(self):
        self.assertEqual(self.tier(), ("high", ["checkm_high"]))
        self.assertEqual(self.tier(assembly_level="Complete Genome", checkm_completeness="", checkm_contamination=""),
                         ("high", ["complete_level"]))
        self.assertEqual(self.tier(assembly_level="Chromosome", checkm_completeness="94")[0], "high")
        # a closed genome whose own CheckM fails the medium thresholds is not high quality
        self.assertEqual(self.tier(assembly_level="Chromosome", checkm_completeness="50"),
                         ("low", ["complete_level", "completeness"]))
        self.assertEqual(self.tier(assembly_level="Complete Genome", checkm_contamination="8.5"),
                         ("low", ["complete_level", "contamination"]))
        # boundaries are inclusive
        self.assertEqual(self.tier(checkm_completeness="95", checkm_contamination="2", n_contigs="200")[0], "high")

    def test_medium_high(self):
        self.assertEqual(self.tier(n_contigs="201"), ("medium_high", ["checkm_medium_high"]))
        self.assertEqual(self.tier(checkm_completeness="94.9")[0], "medium_high")
        self.assertEqual(self.tier(checkm_contamination="2.1")[0], "medium_high")
        self.assertEqual(self.tier(checkm_completeness="90", checkm_contamination="5", n_contigs="500",
                                   contig_n50="20000")[0], "medium_high")

    def test_unassessed(self):
        self.assertEqual(self.tier(checkm_completeness="", checkm_contamination=""), ("unassessed", ["no_checkm"]))
        self.assertEqual(self.tier(checkm_contamination="")[0], "unassessed")   # both values are required

    def test_low_with_reasons(self):
        self.assertEqual(self.tier(checkm_completeness="89", n_contigs="600", contig_n50="1000"),
                         ("low", ["completeness", "contigs", "n50"]))
        self.assertEqual(self.tier(checkm_contamination="6")[1], ["contamination"])
        self.assertEqual(self.tier(n_contigs="", contig_n50="", checkm_completeness="94")[1],
                         ["contigs_unknown", "n50_unknown"])

    def test_species_rule_off(self):
        c = dict(atypical="false", is_mag="false", ani_status="OK", species="Streptococcus mitis",
                 assembly_level="Complete Genome")
        self.assertEqual(da.assign_tier(c, None)[0], "high")


class PairCollapsing(unittest.TestCase):
    def test_live_gcf_preferred(self):
        g = da.group_assemblies([ncbi("GCA_000000001.1", "GCF_000000001.1"), ncbi("GCF_000000001.1", "GCA_000000001.1")],
                                [bv("GCA_000000001.1")])
        self.assertEqual(len(g), 1)
        self.assertEqual(da.choose_accession(g[0]), ("GCF_000000001.1", "GCA_000000001.1", "current"))
        c = da.build_candidate(g[0], "Streptococcus pneumoniae")
        self.assertEqual(c["sources"], "ncbi;bvbrc")
        self.assertEqual(c["checkm_source"], "ncbi")          # NCBI CheckM preferred over BV-BRC

    def test_suppressed_gcf_falls_back_to_gca(self):
        g = da.group_assemblies([ncbi("GCA_000000002.1", "GCF_000000002.1", pstatus="suppressed"),
                                 ncbi("GCF_000000002.1", "GCA_000000002.1", status="suppressed")], [])
        self.assertEqual(da.choose_accession(g[0])[:2], ("GCA_000000002.1", "GCF_000000002.1"))

    def test_gcf_known_only_through_paired_field(self):
        g = da.group_assemblies([ncbi("GCA_000000003.1", "GCF_000000003.1")], [])
        self.assertEqual(da.choose_accession(g[0])[0], "GCF_000000003.1")

    def test_highest_live_version(self):
        g = da.group_assemblies([ncbi("GCA_000000004.1", status="replaced"), ncbi("GCA_000000004.2")], [])
        self.assertEqual(len(g), 1)
        self.assertEqual(da.choose_accession(g[0])[0], "GCA_000000004.2")

    def test_bvbrc_only_and_plasmid_records(self):
        recs = [bv("GCA_000000005.1", gid="1313.5", status="Plasmid", length="5000", comp="", cont=""),
                bv("GCA_000000005.1", gid="1313.4")]
        g = da.group_assemblies([], recs)
        c = da.build_candidate(g[0], "Streptococcus pneumoniae")
        self.assertEqual((c["accession"], c["sources"], c["bvbrc_genome_id"], c["checkm_source"]),
                         ("GCA_000000005.1", "bvbrc", "1313.4", "bvbrc"))
        # a group with nothing but a plasmid record yields no candidate
        cands, _, _ = da.finalise(da.group_assemblies([], recs[:1]), None, {}, dict(max_genomes=0))
        self.assertEqual(cands, [])

    def test_bvbrc_with_different_version_joins_group(self):
        g = da.group_assemblies([ncbi("GCA_000000006.2")], [bv("GCA_000000006.1")])
        self.assertEqual(len(g), 1)

    def test_atypical_in_any_member(self):
        g = da.group_assemblies([ncbi("GCA_000000007.1", "GCF_000000007.1", atyp="true"),
                                 ncbi("GCF_000000007.1", "GCA_000000007.1")], [])
        self.assertEqual(da.build_candidate(g[0], None)["atypical"], "true")

    def test_mag_evidence(self):
        rep = {"assembly_info": {"biosample": {"package": "MIMAG.human-gut.6.0", "attributes": []}},
               "organism": {"organism_name": "Streptococcus pneumoniae"}}
        self.assertEqual(da.mag_evidence(rep), ["biosample_package:MIMAG.human-gut.6.0"])
        rep = {"assembly_info": {"atypical": {"is_atypical": True, "warnings": ["derived from metagenome"]}},
               "organism": {"organism_name": "x"}}
        self.assertEqual(da.mag_evidence(rep), ["atypical:derived_from_metagenome"])
        rep = {"assembly_info": {"biosample": {"package": "Pathogen.cl.1.0",
                                               "attributes": [{"name": "metagenome_source", "value": "missing"}]}},
               "organism": {"organism_name": "x"}}
        self.assertEqual(da.mag_evidence(rep), [])


class Selection(unittest.TestCase):
    def pool(self):
        out = []
        for i in range(40):
            tier = "high" if i < 30 else ("medium_high" if i < 38 else "unassessed")
            out.append(dict(accession=f"GCA_{i:09d}.1", tier=tier, assembly_status="current", selected=""))
        out += [dict(accession="GCA_100000000.1", tier="low", assembly_status="current", selected=""),
                dict(accession="GCA_100000001.1", tier="high", assembly_status="suppressed", selected="")]
        return out

    def test_allocate(self):
        # one per non-empty tier, then 9 left shared 29:7:1 -> 7.05/1.70/0.24 -> floors 7/1/0 + remainder to medium_high
        self.assertEqual(da.allocate({"high": 30, "medium_high": 8, "unassessed": 2}, 12),
                         {"high": 8, "medium_high": 3, "unassessed": 1})
        self.assertEqual(da.allocate({"high": 17613, "medium_high": 1368, "unassessed": 67724}, 12),
                         {"high": 3, "medium_high": 1, "unassessed": 8})
        self.assertEqual(da.allocate({"high": 5, "medium_high": 5, "unassessed": 5}, 2),
                         {"high": 1, "medium_high": 1, "unassessed": 0})
        self.assertEqual(da.allocate({"high": 5, "empty": 0}, 2), {"high": 2})
        self.assertEqual(da.allocate({"high": 3}, 0), {"high": 3})
        self.assertEqual(da.allocate({"high": 3, "low": 1}, 10), {"high": 3, "low": 1})
        self.assertEqual(sum(da.allocate({"a": 7, "b": 7, "c": 7}, 10).values()), 10)

    def test_no_cap(self):
        c = self.pool()
        why = da.select_candidates(c)
        self.assertEqual(sum(x["selected"] == "true" for x in c), 40)
        self.assertEqual(why, {"tier_low": 1, "not_live_at_ncbi": 1})

    def test_min_tier_and_unassessed(self):
        c = self.pool()
        da.select_candidates(c, min_tier="high", include_unassessed=False)
        self.assertEqual(sum(x["selected"] == "true" for x in c), 30)
        c = self.pool()
        da.select_candidates(c, include_suppressed=True)
        self.assertEqual(sum(x["selected"] == "true" for x in c), 41)

    def dated_pool(self):
        """The selection pool with a collection year: GCA_...i was collected in 2024 - (i % 25)."""
        out = self.pool()
        for i, c in enumerate(out):
            c["collection_year"] = str(2024 - (i % 25))
            c["sample_project"] = f"PRJ{i % 4}"
        return out

    def test_oldest_quota(self):
        pool = self.dated_pool()
        self.assertEqual(da.oldest_quota(0.0, pool, 100), 0)
        self.assertEqual(da.oldest_quota(0.1, pool, 100), 5)          # min(cap, pool) = 42 -> ceil(4.2)
        self.assertEqual(da.oldest_quota(0.25, pool, 20), 5)
        self.assertEqual(da.oldest_quota(0.1, pool, 0), 0)            # no cap: nothing is dropped
        self.assertEqual(da.oldest_quota(0.5, pool, 0, project_max=2), 4)   # 2 per project x 4 projects

    def test_oldest_reserved(self):
        c = self.dated_pool()
        da.select_candidates(c, max_genomes=12, seed=1, oldest_frac=0.25)
        sel = [x for x in c if x["selected"] == "true"]
        self.assertEqual(len(sel), 12)                                # the reservation comes out of the cap
        years = sorted(int(x["collection_year"]) for x in sel)
        self.assertEqual(years[:3], [2000, 2001, 2002])               # the oldest are always in
        plain = self.dated_pool()
        da.select_candidates(plain, max_genomes=12, seed=1)
        self.assertNotEqual(sorted(x["accession"] for x in sel),
                            sorted(x["accession"] for x in plain if x["selected"] == "true"))

    def test_oldest_needs_a_year(self):
        a, b = self.pool(), self.pool()                               # no collection_year anywhere
        da.select_candidates(a, max_genomes=12, seed=1, oldest_frac=0.5)
        da.select_candidates(b, max_genomes=12, seed=1)
        self.assertEqual([x["accession"] for x in a if x["selected"] == "true"],
                         [x["accession"] for x in b if x["selected"] == "true"])

    def test_oldest_survives_the_project_cap(self):
        c = self.dated_pool()
        da.select_candidates(c, max_genomes=12, seed=1, project_max=2, oldest_frac=0.25)
        sel = [x for x in c if x["selected"] == "true"]
        self.assertEqual(sorted(int(x["collection_year"]) for x in sel)[:3], [2000, 2001, 2002])

    def test_seeded_stratified_cap(self):
        a, b, d = self.pool(), self.pool(), self.pool()
        da.select_candidates(a, max_genomes=12, seed=1)
        da.select_candidates(b, max_genomes=12, seed=1)
        da.select_candidates(d, max_genomes=12, seed=2)
        pick = lambda xs: [x["accession"] for x in xs if x["selected"] == "true"]
        self.assertEqual(len(pick(a)), 12)
        self.assertEqual(pick(a), pick(b))                    # reproducible
        self.assertNotEqual(pick(a), pick(d))                 # seed matters
        tiers = [x["tier"] for x in a if x["selected"] == "true"]
        self.assertEqual((tiers.count("high"), tiers.count("medium_high"), tiers.count("unassessed")), (8, 3, 1))

    def test_bad_min_tier(self):
        with self.assertRaises(ValueError):
            da.eligible_tiers("low", True)


class StubEndToEnd(unittest.TestCase):
    def test_stub_run_writes_contract_columns(self):
        import tempfile, csv
        with tempfile.TemporaryDirectory() as d:
            da.main(["--stub", "--outdir", d])
            with open(os.path.join(d, "candidates.tsv")) as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(list(rows[0].keys()), da.CAND_COLS)
            tiers = {r["accession"]: r["tier"] for r in rows}
            self.assertEqual(tiers["GCF_900000001.1"], "high")
            self.assertEqual(tiers["GCF_900000002.1"], "high")
            self.assertEqual(tiers["GCA_900000003.1"], "medium_high")
            self.assertEqual(tiers["GCA_900000004.1"], "low")
            self.assertEqual(tiers["GCA_900000005.1"], "excluded")
            self.assertEqual(tiers["GCA_900000006.1"], "unassessed")
            self.assertEqual(tiers["GCA_900000012.1"], "low")              # complete, but CheckM contamination 8.5
            with open(os.path.join(d, "selected_accessions.txt")) as fh:
                sel = fh.read().split()
            # default --assembly-levels complete,chromosome: only closed genomes are selected
            self.assertEqual(sorted(sel), ["GCA_900000009.1", "GCA_900000010.1", "GCF_900000002.1", "GCF_900000008.1"])
            level = {r["accession"]: r["assembly_level"] for r in rows}
            self.assertTrue(all(level[a] in ("Complete Genome", "Chromosome") for a in sel))
            with open(os.path.join(d, "discover_summary.txt")) as fh:
                summ = fh.read()
            self.assertIn("level_contig", summ)
            self.assertIn("level_scaffold", summ)
            for r in rows:                                   # contract: no NA/None, booleans true/false
                for k in ("atypical", "is_mag", "selected"):
                    self.assertIn(r[k], ("true", "false"))
                self.assertFalse(any(v in ("NA", "None", "nan") for v in r.values()))


if __name__ == "__main__":
    unittest.main()


class TestBiosampleDedup(unittest.TestCase):
    """One assembly per BioSample (isolate): representative choice and exclusion from selection."""

    def cand(self, acc, bs, tier="high", status="current", level="Contig", comp="99", cont="1", n50="50000",
             contigs="60"):
        return {"accession": acc, "biosample": bs, "tier": tier, "tier_reason": "", "assembly_status": status,
                "assembly_level": level, "checkm_completeness": comp, "checkm_contamination": cont,
                "contig_n50": n50, "n_contigs": contigs, "selected": "false", "duplicate_of": ""}

    def test_better_tier_wins_over_refseq(self):
        a = self.cand("GCF_000000001.1", "SAMN1", tier="unassessed", comp="", cont="")
        b = self.cand("GCA_000000002.1", "SAMN1", tier="high")
        self.assertEqual(da.deduplicate_biosamples([a, b]), (1, 1))
        self.assertEqual(a["duplicate_of"], "GCA_000000002.1")
        self.assertEqual(b["duplicate_of"], "")
        self.assertIn("duplicate_biosample", a["tier_reason"])

    def test_tie_breakers_current_refseq_level_quality_n50(self):
        cases = [
            (dict(status="suppressed"), dict(), "B"),               # current beats suppressed
            (dict(), dict(), "A"),                                  # identical except accession -> GCF (A) beats GCA (B)
            (dict(level="Contig"), dict(level="Complete Genome"), "B"),
            (dict(comp="99", cont="3"), dict(comp="98", cont="0.5"), "B"),   # 99-15=84 < 98-2.5=95.5
            (dict(n50="20000"), dict(n50="90000"), "B"),
        ]
        for ka, kb, want in cases:
            a = self.cand("GCF_000000010.1", "SAMX", **ka)
            b = self.cand("GCA_000000020.1" if want != "A" or ka or kb else "GCA_000000020.1", "SAMX", **kb)
            if (ka, kb) != ({}, {}):
                a["accession"] = "GCA_000000010.1"                   # neutralise the RefSeq rule for the other cases
            da.deduplicate_biosamples([a, b])
            kept = "A" if not a["duplicate_of"] else "B"
            self.assertEqual(kept, want, (ka, kb))

    def test_no_biosample_is_never_merged(self):
        a, b = self.cand("GCA_000000031.1", ""), self.cand("GCA_000000032.1", "")
        self.assertEqual(da.deduplicate_biosamples([a, b]), (0, 0))

    def test_duplicates_are_never_selected(self):
        a = self.cand("GCA_000000041.1", "SAMN9")
        b = self.cand("GCA_000000042.1", "SAMN9")
        c = self.cand("GCA_000000043.1", "SAMN10")
        da.deduplicate_biosamples([a, b, c])
        why = da.select_candidates([a, b, c], min_tier="medium_high", include_unassessed=False)
        self.assertEqual(sorted(x["accession"] for x in (a, b, c) if x["selected"] == "true"),
                         ["GCA_000000041.1", "GCA_000000043.1"])
        self.assertEqual(why["duplicate_biosample"], 1)


class TestSampleProjects(unittest.TestCase):
    """Sample project per assembly (study that collected the isolate) and project-aware selection."""

    def cand(self, acc, bs="", bs_proj=(), asm="", owner="", tier="high"):
        return {"accession": acc, "biosample": bs, "_biosample_projects": list(bs_proj), "bioproject": asm,
                "_owner": owner, "tier": tier, "tier_reason": "", "assembly_status": "current",
                "duplicate_of": "", "selected": "false", "sample_project": "", "sample_project_source": ""}

    def test_ncbi_flat_reads_biosample_projects_and_owner(self):
        rep = {"accession": "GCA_000000001.1", "assembly_info": {
            "bioproject_accession": "PRJNA514245",
            "biosample": {"accession": "SAMN1", "owner": {"name": "NYC DOHMH"},
                          "bioprojects": [{"accession": "PRJNA1"}, {"accession": "PRJNA1"}, {"accession": "PRJNA2"}]}}}
        r = da.ncbi_flat(rep, "taxon")
        self.assertEqual((r["ncbi_bioproject"], r["ncbi_biosample_bioprojects"], r["ncbi_biosample_owner"]),
                         ("PRJNA514245", "PRJNA1;PRJNA2", "NYC DOHMH"))
        self.assertEqual(da.NCBI_REPORT_COLS[-2:], ["ncbi_biosample_bioprojects", "ncbi_biosample_owner"])

    def test_rule_order_and_assembly_only_project(self):
        c = [self.cand("A", "S1", ["PRJNA1"], "PRJNA514245"),          # biosample project
             self.cand("B", "S2", [], "PRJEB3084"),                    # own assembly project
             self.cand("C", "SAMEA3", [], "PRJNA514245", owner="EBI"),  # Pathogen Detection: run study
             self.cand("D", "SAMEA4", [], "PRJNA514245", owner="EBI"),  # no run found: owner
             self.cand("E", "", [], "")]                               # nothing known
        src = da.assign_sample_projects(c, run_studies={"SAMEA3": ["PRJEB7"]})
        self.assertEqual([(x["sample_project"], x["sample_project_source"]) for x in c],
                         [("PRJNA1", "biosample"), ("PRJEB3084", "assembly"), ("PRJEB7", "run_study"),
                          ("owner:EBI", "owner"), ("", "none")])
        self.assertEqual(src["none"], 1)
        self.assertEqual([da.needs_run_study(x) for x in c], [False, False, True, True, False])
        # biosample projects listing only the assembly-only project fall through as well
        x = self.cand("F", "S6", ["PRJNA514245"], "PRJNA514245", owner="Lab")
        da.assign_sample_projects([x])
        self.assertEqual(x["sample_project"], "owner:Lab")

    def test_several_projects_pick_the_umbrella(self):
        c = [self.cand("A", "S1", ["PRJ_SMALL", "PRJ_BIG"]), self.cand("B", "S2", ["PRJ_BIG"]),
             self.cand("C", "S3", ["PRJ_BIG"])]
        da.assign_sample_projects(c)
        self.assertEqual({x["sample_project"] for x in c}, {"PRJ_BIG"})

    def test_parse_ena_runs(self):
        txt = ("run_accession\tsample_accession\tstudy_accession\n"
               "ERR1\tSAMEA1\tPRJEB1\nERR2\tSAMEA1\tPRJEB1\nERR3\tSAMEA1\tPRJEB2\nDRR4\tSAMD4\tPRJDB4\n")
        self.assertEqual(da.parse_ena_runs(txt), {"SAMEA1": ["PRJEB1", "PRJEB2"], "SAMD4": ["PRJDB4"]})
        self.assertEqual(da.parse_ena_runs(""), {})
        with self.assertRaises(ValueError):
            da.parse_ena_runs("something\nelse\n")

    def test_balance_allocate_water_filling(self):
        a = da.balance_allocate({"big": 100, "small": 5, "mid": 20}, 30, seed=1)
        self.assertEqual(sum(a.values()), 30)
        self.assertEqual(a["small"], 5)                                # below the fair share: all kept
        self.assertEqual(sorted([a["big"], a["mid"]]), [12, 13])       # 25 shared, one extra slot seeded
        self.assertEqual(a, da.balance_allocate({"big": 100, "small": 5, "mid": 20}, 30, seed=1))
        self.assertEqual(da.balance_allocate({"a": 3, "b": 4}, 0), {"a": 3, "b": 4})
        self.assertEqual(da.balance_allocate({"a": 3, "b": 4}, 50), {"a": 3, "b": 4})
        self.assertEqual(da.balance_allocate({"a": 50, "b": 50, "c": 1}, 7, seed=3)["c"], 1)

    def pool(self):
        c = [self.cand(f"GCA_{i:09d}.1", f"S{i}", ["PRJ_BIG"]) for i in range(80)]
        c += [self.cand(f"GCA_1{i:08d}.1", f"T{i}", [f"PRJ_{i % 4}"], tier="medium_high") for i in range(20)]
        c += [self.cand("GCA_200000000.1", "U0", [], ""), self.cand("GCA_200000001.1", "U1", [], "")]
        da.assign_sample_projects(c)
        return c

    def test_project_cap(self):
        c = self.pool()
        why = da.select_candidates(c, project_max=3)
        sel = Counter(da.project_key(x) for x in c if x["selected"] == "true")
        self.assertEqual(sel["PRJ_BIG"], 3)
        self.assertTrue(all(v <= 3 for v in sel.values()))
        self.assertEqual(sum(sel.values()), 3 + 4 * 3 + 2)              # unknown projects are singletons
        self.assertEqual(why["project_cap"], 77 + 4 * 2)
        w = [float(x["project_weight"]) for x in c if x["selected"] == "true"]
        self.assertAlmostEqual(sum(w) / len(w), 1.0, places=3)
        self.assertTrue(all(x["project_weight"] == "" for x in c if x["selected"] != "true"))

    def test_project_balance_vs_proportional(self):
        prop, bal = self.pool(), self.pool()
        da.select_candidates(prop, max_genomes=12, seed=5)
        da.select_candidates(bal, max_genomes=12, seed=5, project_balance=True)
        n = lambda cs: Counter(da.project_key(x) for x in cs if x["selected"] == "true")
        self.assertEqual(sum(n(bal).values()), 12)
        self.assertEqual(n(bal)["PRJ_BIG"], 2)                          # 7 groups: 12 = 2,2,2,2,2,1,1
        self.assertGreater(n(prop)["PRJ_BIG"], n(bal)["PRJ_BIG"])
        self.assertGreater(da.effective_n(n(bal)), da.effective_n(n(prop)))

    def test_off_by_default_matches_tier_only(self):
        a, b = self.pool(), self.pool()
        da.select_candidates(a, max_genomes=10, seed=9)
        da.select_candidates(b, max_genomes=10, seed=9, project_max=0, project_balance=False)
        self.assertEqual([x["selected"] for x in a], [x["selected"] for x in b])

    def test_stub_run_with_project_options(self):
        import tempfile, csv
        with tempfile.TemporaryDirectory() as d:
            da.main(["--stub", "--outdir", d, "--project-max", "1", "--resolve-run-studies", "true",
                     "--assembly-levels", "all"])
            with open(os.path.join(d, "candidates.tsv")) as fh:
                rows = {r["accession"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertEqual(list(next(iter(rows.values())).keys()), da.CAND_COLS)
            self.assertEqual((rows["GCA_900000003.1"]["sample_project"], rows["GCA_900000003.1"]["sample_project_source"]),
                             ("PRJEB900003", "run_study"))
            self.assertEqual(rows["GCF_900000002.1"]["sample_project"], "PRJEB900002")
            self.assertEqual(rows["GCA_900000006.1"]["sample_project"], "owner:EBI")
            sel = [r for r in rows.values() if r["selected"] == "true"]
            per = Counter(r["sample_project"] for r in sel)
            self.assertTrue(all(v == 1 for v in per.values()), per)
            with open(os.path.join(d, "run_studies.tsv")) as fh:
                self.assertEqual(fh.read().split(), ["biosample", "study_accessions", "SAMEA900000003", "PRJEB900003"])
            with open(os.path.join(d, "discover_summary.txt")) as fh:
                self.assertIn("effective_projects", fh.read())


class AssemblyLevels(unittest.TestCase):
    def test_parse_levels(self):
        self.assertEqual(da.parse_levels("complete,chromosome"), {"complete genome", "chromosome"})
        self.assertEqual(da.parse_levels(" Complete_Genome , contig"), {"complete genome", "contig"})
        self.assertIsNone(da.parse_levels("all"))
        self.assertIsNone(da.parse_levels(""))
        with self.assertRaises(ValueError):
            da.parse_levels("complete,draft")

    def pool(self):
        out = []
        for i, lv in enumerate(["Complete Genome", "Chromosome", "Scaffold", "Contig", ""]):
            out.append(dict(accession=f"GCA_{i:09d}.1", tier="high", assembly_status="current", assembly_level=lv,
                            selected=""))
        return out

    def test_default_keeps_closed_genomes_only(self):
        c = self.pool()
        why = da.select_candidates(c, assembly_levels=da.parse_levels(da.DEFAULT_LEVELS))
        self.assertEqual([x["assembly_level"] for x in c if x["selected"] == "true"], ["Complete Genome", "Chromosome"])
        self.assertEqual(why, {"level_scaffold": 1, "level_contig": 1, "level_unknown": 1})

    def test_all_levels_is_the_old_behaviour(self):
        a, b = self.pool(), self.pool()
        da.select_candidates(a, assembly_levels=None)
        da.select_candidates(b)
        self.assertEqual([x["selected"] for x in a], [x["selected"] for x in b])
        self.assertTrue(all(x["selected"] == "true" for x in a))

    def test_dedup_prefers_an_allowed_level(self):
        # same isolate: a RefSeq contig-level assembly would normally win over a GenBank complete genome
        draft = dict(accession="GCF_000000001.1", biosample="SAMN1", tier="high", assembly_status="current",
                     assembly_level="Contig", checkm_completeness="99.9", checkm_contamination="0.1")
        closed = dict(accession="GCA_000000002.1", biosample="SAMN1", tier="high", assembly_status="current",
                      assembly_level="Complete Genome", checkm_completeness="99", checkm_contamination="0.5")
        da.deduplicate_biosamples([draft, closed])
        self.assertEqual(closed["duplicate_of"], "GCF_000000001.1")          # no level filter: RefSeq first
        da.deduplicate_biosamples([draft, closed], da.parse_levels("complete"))
        self.assertEqual((draft["duplicate_of"], closed["duplicate_of"]), ("GCA_000000002.1", ""))
