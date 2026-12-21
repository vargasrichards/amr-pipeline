#!/usr/bin/env python3
"""
discover_assemblies.py - find every public assembly of one bacterial species (or NCBI taxon) in NCBI Datasets
and BV-BRC, collapse GCA/GCF pairs, assign quality tiers from the REPORTED metrics and select the assemblies to
download.  Species-agnostic; stdlib only (Python >= 3.8).

Inputs (network)
  NCBI Datasets v2  GET  /genome/taxon/<taxid>/dataset_report   (paged: page_size 1000 + page_token)
                    GET  /taxonomy/taxon/<name|taxid>            (resolves --species to a taxid)
                    GET  /genome/accession/<acc,...>/dataset_report  (BV-BRC-only accessions, batches of 50)
  BV-BRC data API   POST /api/genome/  RQL eq(taxon_lineage_ids,<taxid>)  (paged: limit(25000,offset))
  ENA portal API    POST /ena/portal/api/search  result=read_run (only with --resolve-run-studies true)
  AllTheBacteria    --atb-table atb_genomes.tsv (bin/atb_genomes.py, from `atb query` in ATB_QUERY), with
                    --sources ...,atb: ATB's uniform short-read assemblies become candidates (accession = BioSample,
                    assembly level Contig, CheckM2 from ATB).  An isolate that also has an NCBI assembly keeps the
                    NCBI one (BioSample deduplication).
  The NCBI api-key header (env NCBI_API_KEY) is only ever sent to api.ncbi.nlm.nih.gov.

Outputs (in --outdir, default 'discover'; schemas in docs/CONTRACT.md)
  candidates.tsv          one row per unique assembly (GCA/GCF pair collapsed) with tier, tier_reason, selected
  ncbi_reports.tsv        one row per NCBI dataset_report (flattened; found_via = taxon | accession_lookup)
  bvbrc_genomes.tsv       one row per BV-BRC genome record (including plasmid-only records, which are not used)
  selected_accessions.txt one accession per line = input of `fetch_genomes.py resolve` (NCBI assemblies only)
  selected_atb.tsv        sample, url: selected AllTheBacteria assemblies (input of `atb_genomes.py download`)
  discover_summary.txt    counts per source x tier, source overlap, exclusion / low-tier / non-selection reasons,
                          sample projects (eligible vs selected, effective number of projects)
  run_studies.tsv         BioSample -> sequencing-run study (ENA), only with --resolve-run-studies true
  discover_provenance.json

Sample projects (sampling-bias correction; docs/CONTRACT.md "Sample projects")
  Each assembly gets the BioProject of the study that collected the isolate (sample_project), first match wins:
    biosample   a BioProject linked to the BioSample (NCBI dataset_report biosample.bioprojects)
    assembly    the assembly's own BioProject, unless it is an assembly-only project (--assembly-only-projects,
                default PRJNA514245 = NCBI Pathogen Detection re-assemblies of public reads)
    run_study   the ENA study of the BioSample's sequencing runs (--resolve-run-studies true; POST to the ENA portal
                API, only for eligible assemblies still without a project)
    owner       'owner:<BioSample owner>' (e.g. owner:EBI) when nothing better is known
  --project-max N caps the assemblies selected from one project; --project-balance true shares --max-genomes
  equally between projects (water-filling) instead of drawing in proportion to their size.  Selected assemblies get
  project_weight = (selected / projects) / selected in its project, so a weighted estimate counts every project equally.

Offline modes
  --from-tables NCBI_TSV BVBRC_TSV  rebuild candidates from saved tables (re-tier with new thresholds, no network)
  --stub                            synthetic records through the same code path (for `nextflow -stub`)

Tier rules (docs/CONTRACT.md, "Quality tiers"), first match wins:
  excluded     atypical (unless --allow-atypical), MAG/metagenome-derived, NCBI ANI check Failed, species != target
  high         assembly level Complete Genome/Chromosome (unless a reported CheckM fails --min-completeness /
               --max-contamination: then low), or completeness>=95, contamination<=2, contigs<=200
  medium_high  completeness>=90, contamination<=5, contigs<=500, N50>=20000
  unassessed   no reported CheckM
  low          otherwise

Assembly levels (--assembly-levels, default complete,chromosome): only assemblies at these NCBI levels are selected
  (complete = Complete Genome, chromosome, scaffold, contig; 'all' = no level filter).  The default keeps whole,
  closed genomes and leaves scaffold- and contig-level drafts out; they are still tiered and listed in candidates.tsv
  (not-selected reason level_<level>, or level_unknown when no level is reported).
"""
import argparse, csv, datetime as dt, hashlib, json, os, random, re, sys, time, urllib.error, urllib.parse, urllib.request
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import fetch_genomes as fg  # noqa: E402  (shared HTTP layer, rate limiter, NCBI flattening, BV-BRC POST)
import atb_genomes as atb  # noqa: E402  (AllTheBacteria records)

# ------------------------------------------------------------------------------------------------ constants
CAND_COLS = ["accession", "paired_accession", "sources", "organism", "species", "taxid", "strain", "biosample",
             "assembly_level",
             "assembly_status", "release_date", "collection_year", "n_contigs", "contig_n50", "genome_length", "gc_percent",
             "checkm_completeness", "checkm_contamination", "checkm_source", "ani_status", "atypical",
             "atypical_reasons", "is_mag", "bvbrc_genome_id", "bvbrc_genome_quality", "tier", "tier_reason",
             "selected", "duplicate_of", "bioproject", "sample_project", "sample_project_source", "project_weight"]
NCBI_EXTRA = ["accession", "found_via", "ncbi_paired_status", "ncbi_atypical", "ncbi_atypical_reasons",
              "ncbi_is_mag", "ncbi_mag_evidence", "ncbi_suppression_reason", "ncbi_refseq_category",
              "ncbi_biosample_package", "ncbi_gc_from_counts"]
NCBI_PROJECT_COLS = ["ncbi_biosample_bioprojects", "ncbi_biosample_owner"]
NCBI_REPORT_COLS = NCBI_EXTRA + [c for c in fg.NCBI_COLS if c not in NCBI_EXTRA] + NCBI_PROJECT_COLS
BV_FIELDS = ["assembly_accession", "genome_id", "genome_name", "species", "genome_quality", "genome_status",
             "contigs", "contig_n50", "genome_length", "gc_content", "checkm_completeness", "checkm_contamination",
             "taxon_id", "biosample_accession", "bioproject_accession", "collection_year"]
TIERS = ["high", "medium_high", "unassessed", "low", "excluded"]
COMPLETE_LEVELS = {"complete genome", "chromosome"}
LEVEL_TOKENS = {"complete": "complete genome", "complete_genome": "complete genome", "chromosome": "chromosome",
                "scaffold": "scaffold", "contig": "contig"}
DEFAULT_LEVELS = "complete,chromosome"     # whole, closed genomes; drafts only when asked for
MAG_PACKAGES = ("MIMAG", "MISAG", "MIUVIG")
MAG_ATTRIBUTES = {"metagenome_source", "metagenome-source", "derived_from_metagenome"}
# BioProjects that hold re-assemblies of other studies' reads, not samples: never a sample project
ASSEMBLY_ONLY_PROJECTS = ("PRJNA514245",)          # NCBI Pathogen Detection Assembly Project
PROJECT_SOURCES = ("biosample", "assembly", "run_study", "owner", "none")
ENA_SEARCH = "https://www.ebi.ac.uk/ena/portal/api/search"
DEFAULT_THRESHOLDS = dict(high_min_completeness=95.0, high_max_contamination=2.0, high_max_contigs=200,
                          min_completeness=90.0, max_contamination=5.0, max_contigs=500, min_n50=20000,
                          allow_atypical=False)


# ------------------------------------------------------------------------------------------------ small helpers
def fnum(x):
    """String/number -> float, or None for empty/unparseable values."""
    try:
        return float(str(x).replace(",", "")) if x not in (None, "") else None
    except ValueError:
        return None


def fmt_num(x, digits=2):
    """Float -> compact string ('' for None; integers without decimals)."""
    if x is None:
        return ""
    if float(x).is_integer():
        return str(int(x))
    s = f"{x:.{digits}f}"
    return s.rstrip("0").rstrip(".") if "." in s else s


def truthy(x):
    """'true'/True/'1'/'yes' -> True."""
    return str(x).strip().lower() in ("true", "1", "yes", "y")


def tf(b):
    """Bool -> contract boolean string."""
    return "true" if b else "false"


def normalise_species(name):
    """Organism name -> binomial species name.

    Drops brackets/quotes, keeps a leading 'Candidatus', keeps 'Genus sp.' for unnamed species and cuts everything
    after the second token (strain, subsp., serovar, serotype ...).  '' for empty input.
    """
    t = re.sub(r"[\[\]'\"]", "", name or "").split()
    pre = ""
    if t and t[0].lower() == "candidatus":
        pre, t = "Candidatus ", t[1:]
    if not t:
        return ""
    if len(t) == 1:
        return pre + t[0]
    if t[1].lower() in ("sp.", "sp"):
        return pre + t[0] + " sp."
    return pre + t[0] + " " + t[1]


def species_key(sp):
    """Species name -> key with every non-alphanumeric run replaced by '_' (matches speciesKey() in main.nf)."""
    return re.sub(r"[^A-Za-z0-9]+", "_", sp or "").strip("_") or "unknown"


def same_species(a, b):
    """Case-insensitive comparison of two organism names at the binomial level."""
    return normalise_species(a).lower() == normalise_species(b).lower()


def acc_parts(acc):
    """'GCF_000221985.1' -> ('GCF', '000221985', 1); None if not an assembly accession."""
    m = fg.ACC_RE.match((acc or "").strip().upper())
    if not m:
        return None
    return m.group(1), m.group(2), int(m.group(3) or 0)


# ------------------------------------------------------------------------------------------------ NCBI
def mag_evidence(rep):
    """List of reasons why an NCBI report looks metagenome-derived / environmental ([] = isolate)."""
    ai = rep.get("assembly_info", {}) or {}
    ev = []
    warns = [str(w) for w in ((ai.get("atypical") or {}).get("warnings") or [])]
    if any("metagenom" in w.lower() for w in warns):
        ev.append("atypical:derived_from_metagenome")
    bs = ai.get("biosample") or {}
    pkg = str(bs.get("package") or "")
    if pkg.upper().startswith(MAG_PACKAGES):
        ev.append("biosample_package:" + pkg)
    for at in bs.get("attributes", []) or []:
        n = str(at.get("name", "")).lower()
        if n in MAG_ATTRIBUTES and str(at.get("value", "")).strip().lower() not in ("", "missing", "not applicable", "no", "false"):
            ev.append("biosample_attribute:" + n)
        if n == "environmental_sample" and truthy(at.get("value")):
            ev.append("biosample_attribute:environmental_sample")
    org = str((rep.get("organism") or {}).get("organism_name", "")).lower()
    if "metagenome" in org or org.startswith("uncultured"):
        ev.append("organism_name")
    return sorted(set(ev))


def gc_from_counts(stats):
    """Precise GC% from gc_count/atgc_count (NCBI gc_percent is rounded); None if unavailable."""
    gc, atgc = fnum(stats.get("gc_count")), fnum(stats.get("atgc_count"))
    return 100.0 * gc / atgc if gc is not None and atgc else None


def ncbi_flat(rep, found_via):
    """NCBI dataset_report -> flat dict with NCBI_REPORT_COLS (pure function)."""
    row = fg.flatten_ncbi(rep)
    ai = rep.get("assembly_info", {}) or {}
    atyp = ai.get("atypical") or {}
    mag = mag_evidence(rep)
    row.update({
        "accession": rep.get("accession", ""),
        "found_via": found_via,
        "ncbi_paired_status": fg._s((ai.get("paired_assembly") or {}).get("status")),
        "ncbi_atypical": tf(bool(atyp.get("is_atypical"))),
        "ncbi_atypical_reasons": ";".join(fg._s(w) for w in atyp.get("warnings") or []),
        "ncbi_is_mag": tf(bool(mag)),
        "ncbi_mag_evidence": ";".join(mag),
        "ncbi_suppression_reason": fg._s(ai.get("suppression_reason")),
        "ncbi_refseq_category": fg._s(ai.get("refseq_category")),
        "ncbi_biosample_package": fg._s((ai.get("biosample") or {}).get("package")),
        "ncbi_gc_from_counts": fmt_num(gc_from_counts(rep.get("assembly_stats", {}) or {}), 3),
        "ncbi_biosample_bioprojects": ";".join(dict.fromkeys(
            fg._s(p.get("accession")) for p in ((ai.get("biosample") or {}).get("bioprojects") or []) if p.get("accession"))),
        "ncbi_biosample_owner": fg._s(((ai.get("biosample") or {}).get("owner") or {}).get("name")),
    })
    return {c: row.get(c, "") for c in NCBI_REPORT_COLS}


def resolve_taxon(query):
    """Species name or taxid -> (taxid, scientific name, rank) via NCBI Datasets taxonomy."""
    st, j = fg.http_get(f"{fg.API}/taxonomy/taxon/{urllib.parse.quote(str(query))}")
    nodes = (j or {}).get("taxonomy_nodes", []) if st == 200 else []
    tax = (nodes[0].get("taxonomy") if nodes else None) or {}
    if not tax.get("tax_id"):
        raise SystemExit(f"[discover] NCBI taxonomy could not resolve '{query}' (HTTP {st}): {str(j)[:300]}")
    return str(tax["tax_id"]), tax.get("organism_name", ""), str(tax.get("rank", "")).upper()


def fetch_ncbi_taxon(taxid, log_every=10):
    """All NCBI dataset_reports under `taxid` (GenBank + RefSeq), flattened page by page."""
    rows, token, page, total = [], None, 0, None
    while True:
        url = f"{fg.API}/genome/taxon/{taxid}/dataset_report?page_size=1000&filters.assembly_source=all"
        if token:
            url += "&page_token=" + urllib.parse.quote(token)
        st, j = fg.http_get(url, timeout=600)
        if st != 200:
            raise RuntimeError(f"NCBI taxon dataset_report HTTP {st}: {str(j)[:300]}")
        total = j.get("total_count", total)
        rows.extend(ncbi_flat(r, "taxon") for r in j.get("reports", []))
        page += 1
        if page % log_every == 0:
            print(f"[discover] NCBI page {page}: {len(rows)}/{total} reports", file=sys.stderr, flush=True)
        token = j.get("next_page_token")
        if not token:
            break
    if total is not None and len(rows) != int(total):
        print(f"[discover] WARNING: NCBI total_count={total} but {len(rows)} reports received", file=sys.stderr)
    return rows


def lookup_ncbi_accessions(accs):
    """Flattened dataset_reports for explicit accessions (used for BV-BRC-only assemblies)."""
    reps = fg.fetch_reports(sorted(set(accs))) if accs else {}
    return [ncbi_flat(r, "accession_lookup") for r in reps.values()]


# ------------------------------------------------------------------------------------------------ BV-BRC
def fetch_bvbrc_taxon(taxid, page=25000):
    """All BV-BRC genome records whose lineage contains `taxid` (BV_FIELDS only)."""
    rows, offset = [], 0
    sel = ",".join(BV_FIELDS)
    while True:
        rql = f"eq(taxon_lineage_ids,{taxid})&select({sel})&sort(+genome_id)&limit({page},{offset})"
        st, recs = fg.bv_post("genome", rql, timeout=600)
        if st != 200 or not isinstance(recs, list):
            raise RuntimeError(f"BV-BRC genome query HTTP {st}: {str(recs)[:300]}")
        rows.extend({f: fg._s(r.get(f)) for f in BV_FIELDS} for r in recs)
        print(f"[discover] BV-BRC offset {offset}: +{len(recs)} records", file=sys.stderr, flush=True)
        if len(recs) < page:
            break
        offset += page
    return rows


def bvbrc_rank(rec):
    """Sort key: preferred BV-BRC record for one assembly (not plasmid, not Deprecated, Good quality, longest)."""
    status = rec.get("genome_status", "").lower()
    good = rec.get("genome_quality", "").lower() == "good"
    return (status == "plasmid", status == "deprecated", not good, -(fnum(rec.get("genome_length")) or 0),
            rec.get("genome_id", ""))


def usable_bvbrc(rec):
    """BV-BRC plasmid-only records share the assembly accession of the chromosome record; they are not assemblies."""
    return rec.get("genome_status", "").lower() != "plasmid" and acc_parts(rec.get("assembly_accession")) is not None


# ------------------------------------------------------------------------------------------------ grouping
class _UnionFind:
    """Minimal union-find over hashable keys."""
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        self.p[self.find(a)] = self.find(b)


def group_assemblies(ncbi_rows, bv_rows):
    """Collapse GCA/GCF pairs (and versions of one assembly) into groups.

    Records are linked when they share the 9-digit assembly number (NCBI pairs GCA_x/GCF_x always do) or when an
    NCBI report names the other as paired_accession.  Returns a list of dicts {"ncbi": [rows], "bvbrc": [rows]}
    in a deterministic order.
    """
    uf = _UnionFind()
    for r in ncbi_rows:
        p = acc_parts(r["accession"])
        if not p:
            continue
        uf.find(p[1])
        q = acc_parts(r.get("ncbi_paired_accession"))
        if q:
            uf.union(p[1], q[1])
    for r in bv_rows:
        p = acc_parts(r.get("assembly_accession"))
        if p:
            uf.find(p[1])
    groups = defaultdict(lambda: {"ncbi": [], "bvbrc": []})
    for r in ncbi_rows:
        p = acc_parts(r["accession"])
        if p:
            groups[uf.find(p[1])]["ncbi"].append(r)
    for r in bv_rows:
        p = acc_parts(r.get("assembly_accession"))
        if p:
            groups[uf.find(p[1])]["bvbrc"].append(r)
    return [groups[k] for k in sorted(groups)]


def choose_accession(group):
    """(preferred accession, paired accession, status of preferred) for one group.

    Preference: live GCF (highest version) > live GCA > any NCBI GCF > any NCBI GCA > BV-BRC accession.
    'live' = NCBI assembly_status 'current'.  A GCF that is only known through a GCA's paired_assembly field
    (status current) also counts as live.
    """
    status = {}
    for r in group["ncbi"]:
        status[r["accession"]] = r.get("ncbi_assembly_status", "") or ""
        pa = r.get("ncbi_paired_accession", "")
        if pa and pa not in status and acc_parts(pa):
            status.setdefault(pa, r.get("ncbi_paired_status", "") or "")
    if not status:
        accs = sorted({r["assembly_accession"] for r in group["bvbrc"]}, key=lambda a: (acc_parts(a)[0] != "GCF", -acc_parts(a)[2]))
        acc = accs[0] if accs else ""
        return acc, "", ""

    def key(a):
        pre, _, ver = acc_parts(a)
        return (status[a] != "current", pre != "GCF", -ver, a)

    best = sorted(status, key=key)[0]
    other = [a for a in sorted(status, key=key) if acc_parts(a)[0] != acc_parts(best)[0]]
    return best, (other[0] if other else ""), status[best]


def first(rows, col, prefer=None):
    """First non-empty value of `col`, looking first at the row whose accession == prefer."""
    ordered = sorted(rows, key=lambda r: r.get("accession") != prefer)
    for r in ordered:
        if r.get(col, "") not in ("", None):
            return r[col]
    return ""


def build_candidate(group, target_species):
    """One group -> candidate dict (CAND_COLS without tier/selected).  Pure function."""
    acc, paired, status = choose_accession(group)
    ncbi = group["ncbi"]
    usable_bv = sorted([r for r in group["bvbrc"] if usable_bvbrc(r)], key=bvbrc_rank)
    bv = usable_bv[0] if usable_bv else {}
    in_taxon = any(r.get("found_via") == "taxon" for r in ncbi)
    sources = [s for s, has in (("ncbi", in_taxon), ("bvbrc", bool(bv))) if has]
    organism = first(ncbi, "ncbi_organism", acc) or bv.get("genome_name", "") or bv.get("species", "")
    level = first(ncbi, "ncbi_assembly_level", acc)
    if not level and bv:
        level = {"complete": "Complete Genome"}.get(bv.get("genome_status", "").lower(), "")
    ck_c, ck_x = fnum(first(ncbi, "ncbi_checkm_completeness", acc)), fnum(first(ncbi, "ncbi_checkm_contamination", acc))
    ck_src = "ncbi" if ck_c is not None and ck_x is not None else ""
    if not ck_src:
        ck_c, ck_x = fnum(bv.get("checkm_completeness")), fnum(bv.get("checkm_contamination"))
        ck_src = "bvbrc" if ck_c is not None and ck_x is not None else ""
        if not ck_src:
            ck_c = ck_x = None
    gc = fnum(first(ncbi, "ncbi_gc_from_counts", acc)) or fnum(bv.get("gc_content")) or fnum(first(ncbi, "ncbi_gc_percent", acc))
    atyp = any(truthy(r.get("ncbi_atypical")) for r in ncbi)
    reasons = sorted({w for r in ncbi for w in (r.get("ncbi_atypical_reasons") or "").split(";") if w})
    return {
        "accession": acc, "paired_accession": paired, "sources": ";".join(sources),
        "organism": organism, "species": normalise_species(organism) or normalise_species(bv.get("species", "")),
        "taxid": first(ncbi, "ncbi_tax_id", acc) or bv.get("taxon_id", ""),
        "strain": first(ncbi, "ncbi_strain", acc),
        "biosample": first(ncbi, "ncbi_biosample", acc) or bv.get("biosample_accession", ""),
        "assembly_level": level, "assembly_status": status,
        "release_date": (first(ncbi, "ncbi_release_date", acc) or "")[:10],
        "collection_year": fg.parse_year(first(ncbi, "bs_collection_date", acc)) or
                           fg.parse_year(bv.get("collection_year", "")),
        "n_contigs": first(ncbi, "ncbi_contigs", acc) or bv.get("contigs", ""),
        "contig_n50": first(ncbi, "ncbi_contig_n50", acc) or bv.get("contig_n50", ""),
        "genome_length": first(ncbi, "ncbi_total_length", acc) or bv.get("genome_length", ""),
        "gc_percent": fmt_num(gc, 2),
        "checkm_completeness": fmt_num(ck_c), "checkm_contamination": fmt_num(ck_x), "checkm_source": ck_src,
        "ani_status": first(ncbi, "ncbi_ani_status", acc),
        "atypical": tf(atyp), "atypical_reasons": ";".join(reasons),
        "is_mag": tf(any(truthy(r.get("ncbi_is_mag")) for r in ncbi)),
        "bvbrc_genome_id": bv.get("genome_id", ""), "bvbrc_genome_quality": bv.get("genome_quality", ""),
        "tier": "", "tier_reason": "", "selected": "false", "duplicate_of": "",
        "bioproject": first(ncbi, "ncbi_bioproject", acc) or bv.get("bioproject_accession", ""),
        "sample_project": "", "sample_project_source": "", "project_weight": "",
        # internal (not written): inputs of assign_sample_projects()
        "_biosample_projects": [x for x in first(ncbi, "ncbi_biosample_bioprojects", acc).split(";") if x],
        "_owner": first(ncbi, "ncbi_biosample_owner", acc),
    }


def atb_candidate(r, target_species=None):
    """atb_genomes.tsv row -> candidate dict (CAND_COLS + internal _url).  Pure function.

    AllTheBacteria assemblies are named by their BioSample and are short-read drafts (assembly level Contig); their
    CheckM2, contig count, N50, length and GC come from ATB.  assembly_status stays empty (not an NCBI assembly)."""
    sp = r.get("species") or atb.gtdb_species(r.get("sylph_species", ""))
    return {
        "accession": r["sample"], "paired_accession": "", "sources": "atb",
        "organism": r.get("sylph_species", "") or sp, "species": normalise_species(sp), "taxid": "", "strain": "",
        "biosample": r["sample"], "assembly_level": "Contig", "assembly_status": "", "release_date": "",
        "collection_year": fg.parse_year(r.get("collection_date", "")),
        "n_contigs": r.get("n_contigs", ""), "contig_n50": r.get("contig_n50", ""),
        "genome_length": r.get("genome_length", ""), "gc_percent": r.get("gc_percent", ""),
        "checkm_completeness": fmt_num(fnum(r.get("checkm_completeness"))),
        "checkm_contamination": fmt_num(fnum(r.get("checkm_contamination"))),
        "checkm_source": "atb" if fnum(r.get("checkm_completeness")) is not None
                                  and fnum(r.get("checkm_contamination")) is not None else "",
        "ani_status": "", "atypical": "false", "atypical_reasons": "", "is_mag": "false",
        "bvbrc_genome_id": "", "bvbrc_genome_quality": "",
        "tier": "", "tier_reason": "", "selected": "false", "duplicate_of": "", "bioproject": "",
        "sample_project": "", "sample_project_source": "", "project_weight": "",
        "_biosample_projects": [], "_owner": "", "_url": r.get("url", ""), "_atb_hq": r.get("hq_filter", ""),
    }


def is_atb(c):
    return c.get("sources") == "atb"


# ------------------------------------------------------------------------------------------------ tiers
def assign_tier(c, target_species=None, thr=None):
    """Quality tier from reported metrics -> (tier, [rule labels]).  Pure function; CONTRACT 'Quality tiers'.

    `c` needs: atypical, is_mag, ani_status, species, assembly_level, checkm_completeness, checkm_contamination,
    n_contigs, contig_n50 (strings or numbers; '' = unknown).  target_species=None disables the species rule.
    """
    t = dict(DEFAULT_THRESHOLDS, **(thr or {}))
    excl = []
    if truthy(c.get("atypical")) and not t["allow_atypical"]:
        excl.append("atypical")
    if truthy(c.get("is_mag")):
        excl.append("mag")
    if str(c.get("ani_status", "")).strip().lower() == "failed":
        excl.append("ani_failed")
    if target_species and not same_species(c.get("species", ""), target_species):
        excl.append("species_mismatch")
    if excl:
        return "excluded", excl
    comp, cont = fnum(c.get("checkm_completeness")), fnum(c.get("checkm_contamination"))
    ctg, n50 = fnum(c.get("n_contigs")), fnum(c.get("contig_n50"))
    has_ck = comp is not None and cont is not None
    if str(c.get("assembly_level", "")).strip().lower() in COMPLETE_LEVELS:
        # a closed genome is high quality unless its own reported CheckM says it is incomplete or contaminated
        bad = ([] if not has_ck else
               (["completeness"] if comp < t["min_completeness"] else []) +
               (["contamination"] if cont > t["max_contamination"] else []))
        return ("low", ["complete_level"] + bad) if bad else ("high", ["complete_level"])
    if has_ck and comp >= t["high_min_completeness"] and cont <= t["high_max_contamination"] \
            and ctg is not None and ctg <= t["high_max_contigs"]:
        return "high", ["checkm_high"]
    if not has_ck:
        return "unassessed", ["no_checkm"]
    fails = []
    if comp < t["min_completeness"]:
        fails.append("completeness")
    if cont > t["max_contamination"]:
        fails.append("contamination")
    if ctg is None:
        fails.append("contigs_unknown")
    elif ctg > t["max_contigs"]:
        fails.append("contigs")
    if n50 is None:
        fails.append("n50_unknown")
    elif n50 < t["min_n50"]:
        fails.append("n50")
    if not fails:
        return "medium_high", ["checkm_medium_high"]
    return "low", fails


# ------------------------------------------------------------------------------------------------ BioSample deduplication
LEVEL_RANK = {"complete genome": 0, "chromosome": 1, "scaffold": 2, "contig": 3}


def representative_key(c):
    """Sort key (lower = better) for choosing one assembly per BioSample.

    Order: best tier > current at NCBI (an AllTheBacteria re-assembly counts as current) > NCBI over ATB > RefSeq (GCF)
    > assembly level (complete first) > CheckM quality
    (completeness - 5 x contamination; missing = worst) > larger contig N50 > fewer contigs > accession (stable).
    """
    tier = TIERS.index(c.get("tier")) if c.get("tier") in TIERS else len(TIERS)
    comp, cont = fnum(c.get("checkm_completeness")), fnum(c.get("checkm_contamination"))
    quality = comp - 5 * cont if comp is not None and cont is not None else float("-inf")
    return (tier, c.get("assembly_status") != "current" and not is_atb(c), is_atb(c),
            not c.get("accession", "").startswith("GCF_"),
            LEVEL_RANK.get((c.get("assembly_level") or "").lower(), 9), -quality,
            -(fnum(c.get("contig_n50")) or 0), fnum(c.get("n_contigs")) or float("inf"), c.get("accession", ""))


def deduplicate_biosamples(cands, levels=None):
    """Keep one assembly per BioSample (in place).

    Different assemblies of one isolate (e.g. a submitter's assembly and NCBI Pathogen Detection's re-assembly of the
    same reads) share a BioSample but not a GCA/GCF pair, so pair collapsing alone does not remove them.  Every
    candidate except the representative (representative_key) gets duplicate_of = <representative accession> and the
    tier_reason label 'duplicate_biosample'; select_candidates() never selects them.  Candidates without a BioSample
    are left alone.  With `levels` (parse_levels()), an assembly at an allowed level always wins over one at a
    level that would not be selected, so an isolate is never lost to a draft that the level filter then drops.
    Returns (n_biosamples_with_duplicates, n_assemblies_marked).
    """
    groups = defaultdict(list)
    for c in cands:
        c["duplicate_of"] = ""
        if c.get("biosample"):
            groups[c["biosample"]].append(c)
    n_groups = n_marked = 0
    for members in groups.values():
        if len(members) < 2:
            continue
        n_groups += 1
        members.sort(key=lambda c: (not level_ok(c, levels),) + representative_key(c))
        keep = members[0]["accession"]
        for c in members[1:]:
            c["duplicate_of"] = keep
            c["tier_reason"] = ";".join([x for x in (c.get("tier_reason") or "").split(";") if x] + ["duplicate_biosample"])
            n_marked += 1
    return n_groups, n_marked


def eligible_tiers(min_tier, include_unassessed):
    """Tiers that may be selected for download."""
    if min_tier not in ("high", "medium_high"):
        raise ValueError(f"min_tier must be 'high' or 'medium_high', not {min_tier!r}")
    tiers = ["high"] if min_tier == "high" else ["high", "medium_high"]
    return tiers + (["unassessed"] if include_unassessed else [])


def allocate(counts, total):
    """Stratified allocation of `total` slots over {tier: n}; never exceeds n.

    Every non-empty tier first gets one slot (when total allows), the remaining slots are shared in proportion to
    the tier sizes by the largest-remainder method (ties broken by tier order).
    """
    counts = {k: v for k, v in counts.items() if v > 0}
    n_all = sum(counts.values())
    if total <= 0 or total >= n_all:
        return dict(counts)
    order = lambda k: TIERS.index(k) if k in TIERS else 99
    base = {k: 0 for k in counts}
    if total >= len(counts):
        base = {k: 1 for k in counts}
    left = {k: counts[k] - base[k] for k in counts}
    rest_total = total - sum(base.values())
    n_left = sum(left.values())
    raw = {k: rest_total * left[k] / n_left if n_left else 0 for k in counts}
    alloc = {k: base[k] + int(raw[k]) for k in counts}
    rest = total - sum(alloc.values())
    for k in sorted(counts, key=lambda k: (-(raw[k] - int(raw[k])), order(k), k))[:rest]:
        alloc[k] += 1
    return alloc


def parse_levels(spec):
    """--assembly-levels -> set of lower-case NCBI assembly levels, or None (= every level, no filter)."""
    toks = [t.strip().lower().replace(" ", "_") for t in str(spec or "").split(",") if t.strip()]
    if not toks or "all" in toks:
        return None
    bad = [t for t in toks if t not in LEVEL_TOKENS]
    if bad:
        raise ValueError(f"assembly levels must be from {sorted(set(LEVEL_TOKENS) - {'complete_genome'})} or all, "
                         f"not {bad}")
    return {LEVEL_TOKENS[t] for t in toks}


def level_ok(c, levels):
    """True when the candidate's assembly level is allowed (levels None = no filter)."""
    return levels is None or (c.get("assembly_level") or "").strip().lower() in levels


def level_reason(c):
    """Non-selection label for a level outside --assembly-levels."""
    lv = (c.get("assembly_level") or "").strip().lower()
    return "level_" + (lv.replace(" ", "_") if lv else "unknown")


def is_eligible(c, ok_tiers, include_suppressed=False, levels=None):
    """Reason the candidate cannot be selected ('' = eligible); same order as the non-selection counts."""
    if c.get("duplicate_of"):
        return "duplicate_biosample"
    if not level_ok(c, levels):
        return level_reason(c)
    if c["tier"] not in ok_tiers:
        return "tier_" + c["tier"]
    if c.get("assembly_status") != "current" and not include_suppressed and not is_atb(c):
        return "not_live_at_ncbi"
    return ""


def project_key(c):
    """Grouping key for project-aware selection: sample_project, or the accession itself when unknown (singleton)."""
    return c.get("sample_project") or "unknown:" + c.get("accession", "")


def balance_allocate(sizes, total, seed=42):
    """Equal share of `total` slots over {project: n} (water-filling); never exceeds n.

    Projects smaller than the fair share keep all their members and the rest is shared again between the larger
    ones; the last indivisible slots go to a seeded random subset of the projects that still have members left.
    total <= 0 or >= sum(sizes) keeps everything.
    """
    sizes = {k: v for k, v in sizes.items() if v > 0}
    if total <= 0 or total >= sum(sizes.values()):
        return dict(sizes)
    alloc, left, todo = {}, total, sorted(sizes, key=lambda k: (sizes[k], k))
    while todo:
        share = left // len(todo)
        small = [k for k in todo if sizes[k] <= share]
        if not small:
            break
        for k in small:
            alloc[k] = sizes[k]
            left -= sizes[k]
        todo = [k for k in todo if k not in small]
    if todo:
        share, extra = divmod(left, len(todo))
        lucky = set(random.Random(f"{seed}:balance").sample(sorted(todo), extra))
        for k in todo:
            alloc[k] = share + (k in lucky)
    return alloc


def stratified_pick(members, n, seed, label):
    """Seeded sample of n members, stratified by tier (allocate()); returns the set of id()s kept."""
    if n >= len(members):
        return set(map(id, members))
    by_tier = defaultdict(list)
    for c in sorted(members, key=lambda c: c["accession"]):
        by_tier[c["tier"]].append(c)
    keep = set()
    for tier, k in allocate({t: len(v) for t, v in by_tier.items()}, n).items():
        keep |= set(map(id, random.Random(f"{seed}:{label}:{tier}").sample(by_tier[tier], k)))
    return keep


def collection_year(c):
    """Candidate collection year as an int, or None when it is missing or unparseable."""
    y = fnum(c.get("collection_year"))
    return int(y) if y is not None and 1800 <= y <= dt.date.today().year + 1 else None


def oldest_quota(frac, pool, max_genomes=0, project_max=0):
    """How many of the oldest assemblies to keep aside: a share of what the caps will leave.

    With --max-genomes that is the cap itself; with only a project cap it is what the project cap allows
    (project_max x projects); with no cap at all nothing is dropped, so nothing has to be reserved.
    """
    f = float(frac or 0.0)
    if f <= 0 or not pool:
        return 0
    if int(max_genomes or 0) > 0:
        n = int(max_genomes)
    elif int(project_max or 0) > 0:
        n = int(project_max) * len({project_key(c) for c in pool})
    else:
        return 0
    return min(len(pool), int(-(-f * min(n, len(pool)) // 1)))


def pick_oldest(pool, n):
    """The n oldest eligible candidates (by collection year, then accession); those without a year are last."""
    dated = [c for c in pool if collection_year(c) is not None]
    dated.sort(key=lambda c: (collection_year(c), c["accession"]))
    return set(map(id, dated[:n]))


def select_candidates(cands, min_tier="medium_high", include_unassessed=True, max_genomes=0, seed=42,
                      include_suppressed=False, project_max=0, project_balance=False, oldest_frac=0.0,
                      assembly_levels=None):
    """Set c['selected'] (and project_weight) in place; returns Counter of non-selection reasons.

    Eligible = tier in eligible_tiers(), not a BioSample duplicate, assembly level in assembly_levels (a set from
    parse_levels(); None = any level) and assembly_status == 'current' (unless include_suppressed).  Then, in this order:
      oldest_frac > 0      the oldest oldest_frac of the quota (by collection year) is reserved first and is
                           exempt from both caps, so the early isolates that carry the historical signal of a
                           lineage survive a sample dominated by recent outbreak sequencing.
      project_max > 0      at most project_max assemblies per sample project (seeded, tier-stratified within the
                           project); the rest count as 'project_cap'.  Assemblies without a project are singletons.
      max_genomes > 0      seeded sample of max_genomes: stratified by tier (default), or, with project_balance,
                           shared equally between projects (balance_allocate) and tier-stratified within each.
    Without project_max / project_balance the result is identical to the tier-only selection.
    """
    ok_tiers = eligible_tiers(min_tier, include_unassessed)
    why = Counter()
    pool = []
    for c in cands:
        c["selected"], c["project_weight"] = "false", ""
        r = is_eligible(c, ok_tiers, include_suppressed, assembly_levels)
        c["_eligible"] = not r                          # internal (summary); not written
        if r:
            why[r] += 1
        else:
            pool.append(c)
    total = int(max_genomes or 0)
    reserved = pick_oldest(pool, oldest_quota(oldest_frac, pool, total, project_max))
    if reserved:
        yrs = [collection_year(c) for c in pool if id(c) in reserved]
        print(f"[discover] reserved {len(reserved)} of the oldest assemblies for context "
              f"({min(yrs)}-{max(yrs)}), exempt from the caps", file=sys.stderr, flush=True)
        pool = [c for c in pool if id(c) not in reserved]
        total = max(0, total - len(reserved))
    if int(project_max or 0) > 0:
        groups = defaultdict(list)
        for c in pool:
            groups[project_key(c)].append(c)
        keep = set()
        for g, members in groups.items():
            keep |= stratified_pick(members, int(project_max), seed, "project_max:" + g)
        why["project_cap"] += sum(1 for c in pool if id(c) not in keep)
        pool = [c for c in pool if id(c) in keep]
    if project_balance and total > 0:
        groups = defaultdict(list)
        for c in pool:
            groups[project_key(c)].append(c)
        alloc = balance_allocate({g: len(m) for g, m in groups.items()}, total, seed)
        keep = set()
        for g, members in groups.items():
            keep |= stratified_pick(members, alloc.get(g, 0), seed, "balance:" + g)
    else:
        by_tier = defaultdict(list)
        for c in pool:
            by_tier[c["tier"]].append(c)
        alloc = allocate({k: len(v) for k, v in by_tier.items()}, total)
        keep = set()
        for tier, members in by_tier.items():
            members = sorted(members, key=lambda c: c["accession"])
            rng = random.Random(f"{seed}:{tier}")
            keep |= set(id(c) for c in rng.sample(members, alloc[tier])) if alloc[tier] < len(members) else set(map(id, members))
    for c in pool:
        if id(c) in keep:
            c["selected"] = "true"
        else:
            why["max_genomes_cap"] += 1
    for c in cands:
        if id(c) in reserved:
            c["selected"] = "true"
    set_project_weights(cands)
    return why


def set_project_weights(cands):
    """project_weight for selected assemblies = (n selected / n projects) / n selected in the project (mean 1)."""
    sel = [c for c in cands if c["selected"] == "true"]
    n_per = Counter(project_key(c) for c in sel)
    if not sel:
        return
    scale = len(sel) / len(n_per)
    for c in sel:
        c["project_weight"] = fmt_num(scale / n_per[project_key(c)], 4)


# ------------------------------------------------------------------------------------------------ sample projects
def pick_project(options, freq):
    """One project from several: the most frequent among the candidates (umbrella study), ties by accession."""
    return sorted(options, key=lambda p: (-freq.get(p, 0), p))[0]


def assign_sample_projects(cands, assembly_only=ASSEMBLY_ONLY_PROJECTS, run_studies=None):
    """Set sample_project / sample_project_source in place (rule order: module docstring); returns Counter of sources.

    run_studies: {biosample: [study accessions]} from the ENA lookup (or None).
    """
    ao = set(assembly_only or ())
    run_studies = run_studies or {}
    opts = []
    for c in cands:
        bs = [p for p in c.get("_biosample_projects") or [] if p not in ao]
        asm = c.get("bioproject", "") if c.get("bioproject", "") not in ao else ""
        rs = [p for p in run_studies.get(c.get("biosample", ""), []) if p not in ao]
        opts.append((bs, asm, rs))
    freq = Counter(p for bs, asm, rs in opts for p in set(bs) | ({asm} - {""}) | set(rs))
    for c, (bs, asm, rs) in zip(cands, opts):
        if bs:
            proj, src = pick_project(bs, freq), "biosample"
        elif asm:
            proj, src = asm, "assembly"
        elif rs:
            proj, src = pick_project(rs, freq), "run_study"
        elif c.get("_owner"):
            proj, src = "owner:" + c["_owner"], "owner"
        else:
            proj, src = "", "none"
        c["sample_project"], c["sample_project_source"] = proj, src
    return Counter(c["sample_project_source"] for c in cands)


def needs_run_study(c, assembly_only=ASSEMBLY_ONLY_PROJECTS):
    """True when neither the BioSample nor the assembly names a usable project (ENA lookup candidates)."""
    ao = set(assembly_only or ())
    return bool(c.get("biosample")) and not [p for p in c.get("_biosample_projects") or [] if p not in ao] \
        and (not c.get("bioproject") or c.get("bioproject") in ao)


def parse_ena_runs(text):
    """ENA portal TSV (run_accession, sample_accession, study_accession[, secondary_sample_accession]) ->
    {sample_accession: sorted study accessions}.  Pure function."""
    lines = [l.rstrip("\r") for l in (text or "").splitlines() if l.strip()]
    if not lines:
        return {}
    head = lines[0].split("\t")
    if "sample_accession" not in head or "study_accession" not in head:
        raise ValueError(f"unexpected ENA header: {lines[0][:200]}")
    si, ti = head.index("sample_accession"), head.index("study_accession")
    out = defaultdict(set)
    for l in lines[1:]:
        f = l.split("\t")
        if len(f) > max(si, ti) and f[si] and f[ti]:
            out[f[si]].add(f[ti])
    return {k: sorted(v) for k, v in out.items()}


ENA_LIMITER = fg.RateLimiter(1.0)


def ena_post(form, retries=6, timeout=600):
    """POST a form to the ENA portal search API -> response text.  No NCBI key is ever sent here."""
    data = urllib.parse.urlencode(form).encode()
    headers = {"User-Agent": fg.UA, "Content-Type": "application/x-www-form-urlencoded"}
    last = None
    for attempt in range(retries):
        ENA_LIMITER.wait()
        try:
            req = urllib.request.Request(ENA_SEARCH, data=data, headers=headers, method="POST")
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read().decode()
        except urllib.error.HTTPError as e:
            if e.code == 429 or e.code >= 500:
                last = f"HTTP {e.code}"
            elif e.code == 204:
                return ""
            else:
                raise RuntimeError(f"ENA HTTP {e.code}: {e.read()[:300]!r}")
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError) as e:
            last = repr(e)
        time.sleep(min(2 ** attempt * 2, 120) + random.uniform(0, 1.5))
    raise RuntimeError(f"giving up on ENA after {retries} attempts: {last}")


def fetch_run_studies(biosamples, batch=100):
    """{biosample: [study accessions]} of the sequencing runs of each BioSample (ENA read_run; INSDC-wide, so
    SAMEA/SAMN/SAMD all resolve).  BioSamples without runs are absent.  A failed batch is logged and skipped."""
    out, accs = {}, sorted(set(b for b in biosamples if b))
    for i in range(0, len(accs), batch):
        part = accs[i:i + batch]
        try:
            out.update(parse_ena_runs(ena_post(dict(result="read_run", fields="sample_accession,study_accession",
                                                    includeAccessionType="sample", includeAccessions=",".join(part),
                                                    format="tsv"))))
        except RuntimeError as e:
            print(f"[discover] WARNING: ENA run lookup failed for {len(part)} BioSamples: {e}", file=sys.stderr, flush=True)
        if (i // batch) % 20 == 19:
            print(f"[discover] ENA run studies: {i + len(part)}/{len(accs)} BioSamples queried", file=sys.stderr, flush=True)
    return out


def read_run_studies(path):
    """run_studies.tsv (biosample, study_accessions ';'-joined) -> dict."""
    return {r["biosample"]: [x for x in r.get("study_accessions", "").split(";") if x] for r in read_tsv(path)}


def effective_n(counter):
    """Inverse Simpson index of a Counter (effective number of equally sized groups); 0 when empty."""
    t = sum(counter.values())
    return 1.0 / sum((v / t) ** 2 for v in counter.values()) if t else 0.0


def finalise(groups, target_species, thr, sel_args, assembly_only=ASSEMBLY_ONLY_PROJECTS, run_study_lookup=None,
             atb_rows=()):
    """Groups -> sorted list of complete candidate rows (+ non-selection reason counts, run studies used).

    run_study_lookup: callable(list of BioSamples) -> {biosample: [studies]}, called once for the eligible
    assemblies that have no project (needs_run_study); None = no lookup.
    atb_rows: atb_genomes.tsv rows (AllTheBacteria), tiered with the same rules.
    """
    cands = []
    built = []
    for g in groups:
        if not g["ncbi"] and not any(usable_bvbrc(r) for r in g["bvbrc"]):
            continue                                   # BV-BRC plasmid-only record without an assembly
        c = build_candidate(g, target_species)
        if c["accession"]:
            built.append(c)
    known = {c["accession"] for c in built}
    built += [atb_candidate(r, target_species) for r in atb_rows if r.get("sample") and r["sample"] not in known]
    for c in built:
        tier, reasons = assign_tier(c, target_species, thr)
        if is_atb(c):
            if c["_atb_hq"] and c["_atb_hq"].upper() != "PASS":
                reasons = reasons + ["atb_not_hq"]
        elif c["assembly_status"] and c["assembly_status"] != "current":
            reasons = reasons + ["ncbi_" + c["assembly_status"]]
        elif not c["assembly_status"]:
            reasons = reasons + ["not_at_ncbi"]
        c.update(tier=tier, tier_reason=";".join(reasons))
        cands.append(c)
    cands.sort(key=lambda c: c["accession"])
    n_groups, n_marked = deduplicate_biosamples(cands, sel_args.get("assembly_levels"))
    print(f"[discover] BioSample deduplication: {n_groups} BioSamples with >1 assembly; {n_marked} assemblies marked "
          f"as duplicates", file=sys.stderr, flush=True)
    run_studies = {}
    if run_study_lookup is not None:
        ok = eligible_tiers(sel_args.get("min_tier", "medium_high"), sel_args.get("include_unassessed", True))
        todo = [c["biosample"] for c in cands if not is_eligible(c, ok, sel_args.get("include_suppressed", False),
                                                                 sel_args.get("assembly_levels"))
                and needs_run_study(c, assembly_only)]
        print(f"[discover] looking up sequencing-run studies of {len(todo)} eligible BioSamples without a project",
              file=sys.stderr, flush=True)
        run_studies = run_study_lookup(todo) if todo else {}
    src = assign_sample_projects(cands, assembly_only, run_studies)
    print("[discover] sample project sources: " + ", ".join(f"{k} {src.get(k, 0)}" for k in PROJECT_SOURCES),
          file=sys.stderr, flush=True)
    why = select_candidates(cands, **sel_args)
    return cands, why, run_studies


# ------------------------------------------------------------------------------------------------ I/O
def write_tsv(path, cols, rows):
    """Atomic TSV write with the contract conventions (empty string for missing)."""
    tmp = path + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in cols})
    os.replace(tmp, path)


def file_sha256(path):
    """SHA-256 of a file (provenance)."""
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def read_tsv(path):
    """TSV -> list of dicts (all values stripped strings)."""
    with open(path, newline="") as fh:
        return [{k: (v or "").strip() for k, v in r.items()} for r in csv.DictReader(fh, delimiter="\t")]


def summary_lines(meta, ncbi_rows, bv_rows, cands, why):
    """Human-readable discover_summary.txt."""
    L = [f"{k}\t{v}" for k, v in meta.items()]
    usable = [r for r in bv_rows if usable_bvbrc(r)]
    no_acc = sum(1 for r in bv_rows if acc_parts(r.get("assembly_accession")) is None)
    plasmid = sum(1 for r in bv_rows if r.get("genome_status", "").lower() == "plasmid")
    L += ["", f"ncbi_reports_taxon\t{sum(r['found_via'] == 'taxon' for r in ncbi_rows)}",
          f"ncbi_reports_accession_lookup\t{sum(r['found_via'] == 'accession_lookup' for r in ncbi_rows)}",
          f"bvbrc_records\t{len(bv_rows)}",
          f"bvbrc_records_without_assembly_accession\t{no_acc}\t(BV-BRC-assembled; not downloadable from NCBI; not used)",
          f"bvbrc_records_plasmid\t{plasmid}\t(plasmid-only records; not used)",
          f"bvbrc_records_usable\t{len(usable)}",
          f"unique_assemblies\t{len(cands)}", "", "source overlap (unique assemblies):"]
    for s, n in sorted(Counter(c["sources"] or "(lookup only)" for c in cands).items()):
        L.append(f"  {s}\t{n}")
    L += ["", "tier x source\t" + "\t".join(["ncbi", "bvbrc", "ncbi;bvbrc", "atb", "total"])]
    for t in TIERS:
        row = [sum(1 for c in cands if c["tier"] == t and c["sources"] == s)
               for s in ("ncbi", "bvbrc", "ncbi;bvbrc", "atb")]
        L.append(f"  {t}\t" + "\t".join(map(str, row + [sum(1 for c in cands if c['tier'] == t)])))
    for title, tier in (("exclusion reasons", "excluded"), ("low-tier reasons", "low")):
        L += ["", f"{title} (an assembly can have several):"]
        for k, v in Counter(x for c in cands if c["tier"] == tier for x in c["tier_reason"].split(";") if x).most_common():
            L.append(f"  {k}\t{v}")
    dups = [c for c in cands if c.get("duplicate_of")]
    L += ["", "BioSample deduplication (one assembly per isolate):",
          f"  assemblies_with_biosample\t{sum(1 for c in cands if c.get('biosample'))}",
          f"  biosamples_with_duplicates\t{len({c['duplicate_of'] for c in dups})}",
          f"  assemblies_marked_duplicate\t{len(dups)}",
          f"  unique_isolates\t{len(cands) - len(dups)}"]
    L += ["", f"selected\t{sum(c['selected'] == 'true' for c in cands)}", "selected per tier:"]
    for t, n in sorted(Counter(c["tier"] for c in cands if c["selected"] == "true").items()):
        L.append(f"  {t}\t{n}")
    L += ["not selected:"] + [f"  {k}\t{v}" for k, v in why.most_common()]
    L += project_summary_lines(cands)
    L += ["", "assembly level (unique assemblies; selected):"] + \
         [f"  {k or '(unknown)'}\t{v}\t{sum(1 for c in cands if c['assembly_level'] == k and c['selected'] == 'true')}"
          for k, v in Counter(c["assembly_level"] for c in cands).most_common()]
    L += ["", "assembly status (unique assemblies):"] + \
         [f"  {k or '(not at NCBI)'}\t{v}" for k, v in Counter(c["assembly_status"] for c in cands).most_common()]
    return L


def project_summary_lines(cands, top=15):
    """discover_summary.txt section: sample projects among eligible (non-duplicate, live, eligible tier) assemblies
    and among the selected ones; effective number of projects = inverse Simpson index (unknown = singletons)."""
    pool = [c for c in cands if c.get("_eligible")]
    sel = [c for c in cands if c["selected"] == "true"]
    pe, ps = Counter(project_key(c) for c in pool), Counter(project_key(c) for c in sel)
    L = ["", "sample projects (study that collected the isolate; docs/CONTRACT.md 'Sample projects'):",
         "  source\teligible\tselected"]
    for k in PROJECT_SOURCES:
        L.append(f"  {k}\t{sum(c['sample_project_source'] == k for c in pool)}\t{sum(c['sample_project_source'] == k for c in sel)}")
    L += [f"  projects\t{len(pe)}\t{len(ps)}",
          f"  effective_projects\t{effective_n(pe):.1f}\t{effective_n(ps):.1f}",
          f"  largest_project_share\t{(max(pe.values()) / len(pool) if pool else 0):.3f}\t{(max(ps.values()) / len(sel) if sel else 0):.3f}",
          f"  top {top} projects by eligible assemblies\teligible\tselected"]
    for g, n in pe.most_common(top):
        L.append(f"    {g}\t{n}\t{ps.get(g, 0)}")
    return L


# ------------------------------------------------------------------------------------------------ stub data
def stub_records():
    """Small synthetic NCBI/BV-BRC tables covering every tier (for `nextflow -stub`; no network)."""
    base = {c: "" for c in NCBI_REPORT_COLS}
    def n(acc, paired, level, ctg, n50, comp, cont, ani="OK", atyp="false", mag="false", org="Streptococcus pneumoniae"):
        r = dict(base, accession=acc, found_via="taxon", ncbi_accession=acc, ncbi_paired_accession=paired,
                 ncbi_assembly_status="current", ncbi_paired_status="current" if paired else "",
                 ncbi_organism=org + " strain X", ncbi_tax_id="1313", ncbi_assembly_level=level,
                 ncbi_release_date="2020-01-01", ncbi_contigs=str(ctg), ncbi_contig_n50=str(n50),
                 ncbi_total_length="2100000", ncbi_gc_from_counts="39.7", ncbi_checkm_completeness=comp,
                 ncbi_checkm_contamination=cont, ncbi_ani_status=ani, ncbi_atypical=atyp, ncbi_is_mag=mag,
                 ncbi_bioproject="PRJNA514245", ncbi_biosample="SAMN9" + acc[4:13],
                 ncbi_biosample_bioprojects="PRJNA900001", ncbi_biosample_owner="Stub lab")
        return r
    ncbi = [n("GCA_900000001.1", "GCF_900000001.1", "Contig", 40, 95000, "99.5", "0.4"),
            n("GCF_900000001.1", "GCA_900000001.1", "Contig", 40, 95000, "99.5", "0.4"),
            n("GCA_900000002.1", "GCF_900000002.1", "Complete Genome", 1, 2100000, "", ""),
            n("GCF_900000002.1", "GCA_900000002.1", "Complete Genome", 1, 2100000, "", ""),
            n("GCA_900000003.1", "", "Contig", 300, 25000, "93", "3"),
            n("GCA_900000004.1", "", "Contig", 900, 4000, "80", "9"),
            n("GCA_900000005.1", "", "Contig", 60, 60000, "99", "0.5", atyp="true"),
            n("GCA_900000006.1", "", "Contig", 60, 60000, "", ""),
            # closed genomes (selected under the default --assembly-levels complete,chromosome) and drafts that the
            # level filter leaves out: a high-CheckM scaffold, and a 'complete' genome whose CheckM fails
            n("GCA_900000008.1", "GCF_900000008.1", "Complete Genome", 2, 2080000, "99.8", "0.3"),
            n("GCF_900000008.1", "GCA_900000008.1", "Complete Genome", 2, 2080000, "99.8", "0.3"),
            n("GCA_900000009.1", "", "Chromosome", 1, 2110000, "", ""),
            n("GCA_900000010.1", "", "Complete Genome", 1, 2050000, "99.1", "0.6"),
            n("GCA_900000011.1", "", "Scaffold", 12, 400000, "99.6", "0.2"),
            n("GCA_900000012.1", "", "Complete Genome", 3, 2300000, "97", "8.5")]
    bv = [dict(assembly_accession="GCA_900000007.1", genome_id="1313.9", genome_name="Streptococcus pneumoniae S7",
               species="Streptococcus pneumoniae", genome_quality="Good", genome_status="WGS", contigs="50",
               contig_n50="80000", genome_length="2050000", gc_content="39.6", checkm_completeness="99",
               checkm_contamination="0.3", taxon_id="1313")]
    lookup = [n("GCA_900000007.1", "", "Contig", 50, 80000, "", "")]
    lookup[0]["found_via"] = "accession_lookup"
    # one sample-project source each: biosample (default), assembly, run_study (STUB_RUN_STUDIES), owner
    for r in ncbi + lookup:
        if r["accession"].endswith("900000002.1"):
            r.update(ncbi_biosample_bioprojects="", ncbi_bioproject="PRJEB900002")
        elif r["accession"] == "GCA_900000003.1":
            r.update(ncbi_biosample_bioprojects="", ncbi_biosample="SAMEA900000003")
        elif r["accession"] == "GCA_900000006.1":
            r.update(ncbi_biosample_bioprojects="", ncbi_biosample="SAMEA900000006", ncbi_biosample_owner="EBI")
    return ncbi + lookup, bv


STUB_RUN_STUDIES = {"SAMEA900000003": ["PRJEB900003"]}      # stub ENA answer (no network)


# ------------------------------------------------------------------------------------------------ main
def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    tgt = p.add_mutually_exclusive_group()
    tgt.add_argument("--species", help="species name, e.g. 'Streptococcus pneumoniae'")
    tgt.add_argument("--taxon", help="NCBI taxid (or name) of any rank; the species rule applies only at species rank")
    p.add_argument("--outdir", default="discover")
    p.add_argument("--sources", default="ncbi,bvbrc", help="comma list of ncbi, bvbrc, atb")
    p.add_argument("--atb-table", help="atb_genomes.tsv (bin/atb_genomes.py) for --sources ...,atb")
    p.add_argument("--min-tier", default="medium_high", choices=["high", "medium_high"])
    p.add_argument("--include-unassessed", default="true", help="true/false: also select assemblies without CheckM")
    p.add_argument("--include-suppressed", action="store_true", help="also select assemblies not current at NCBI")
    p.add_argument("--assembly-levels", default=DEFAULT_LEVELS,
                   help="comma list of complete, chromosome, scaffold, contig, or all (default: %(default)s)")
    p.add_argument("--allow-atypical", action="store_true")
    p.add_argument("--max-genomes", type=int, default=0, help="0 = no cap; else seeded tier-stratified sample")
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--oldest-frac", type=float, default=0.0,
                   help="reserve this share of the quota for the oldest assemblies (by collection year)")
    p.add_argument("--project-max", type=int, default=0,
                   help="max assemblies selected per sample project (0 = no cap); see 'Sample projects' above")
    p.add_argument("--project-balance", default="false",
                   help="true/false: share --max-genomes equally between sample projects instead of by size")
    p.add_argument("--resolve-run-studies", default="false",
                   help="true/false: ENA lookup of the run study for eligible assemblies without a project")
    p.add_argument("--run-studies-table", metavar="TSV",
                   help="reuse a run_studies.tsv (biosample, study_accessions) instead of querying ENA")
    p.add_argument("--assembly-only-projects", default=",".join(ASSEMBLY_ONLY_PROJECTS),
                   help="comma list of BioProjects that hold re-assemblies, never a sample project")
    p.add_argument("--ena-rps", type=float, default=1.0, help="max ENA portal requests/s")
    for k, v in DEFAULT_THRESHOLDS.items():
        if k != "allow_atypical":
            p.add_argument("--" + k.replace("_", "-"), type=type(v), default=v)
    p.add_argument("--rps", type=float, default=4.0, help="max NCBI requests/s (<=5, or <=10 with NCBI_API_KEY)")
    p.add_argument("--bvbrc-rps", type=float, default=2.0)
    p.add_argument("--bvbrc-page", type=int, default=25000)
    p.add_argument("--no-accession-lookup", action="store_true",
                   help="do not look up BV-BRC-only accessions at NCBI (status/organism then unknown)")
    p.add_argument("--from-tables", nargs=2, metavar=("NCBI_TSV", "BVBRC_TSV"),
                   help="rebuild candidates from saved ncbi_reports.tsv / bvbrc_genomes.tsv (no network)")
    p.add_argument("--stub", action="store_true", help="synthetic input records (no network), for nextflow -stub")
    p.add_argument("--allow-empty", action="store_true", help="exit 0 even when nothing is selected")
    a = p.parse_args(argv)
    if not (a.species or a.taxon) and not a.stub:
        p.error("one of --species / --taxon is required")
    return a


def main(argv=None):
    a = parse_args(argv)
    t0 = time.time()
    fg.LIMITER, fg.BV_LIMITER = fg.RateLimiter(a.rps), fg.RateLimiter(a.bvbrc_rps)
    global ENA_LIMITER
    ENA_LIMITER = fg.RateLimiter(a.ena_rps)
    if a.project_max < 0:
        sys.exit("--project-max must be >= 0")
    sources = {s.strip() for s in a.sources.split(",") if s.strip()}
    if not sources or sources - {"ncbi", "bvbrc", "atb"}:
        sys.exit(f"--sources must be a comma list of ncbi,bvbrc,atb (got {a.sources!r})")
    if "atb" in sources and not a.atb_table and not a.stub:
        sys.exit("--sources atb needs --atb-table (atb_genomes.tsv from bin/atb_genomes.py)")
    atb_rows = []
    if "atb" in sources:
        atb_rows = (atb.normalise_rows(atb.stub_rows(a.species or "Streptococcus pneumoniae"))
                    if a.stub and not a.atb_table else atb.read_tsv(a.atb_table))
    os.makedirs(a.outdir, exist_ok=True)

    if a.stub:
        taxid, name, rank = "1313", a.species or "Streptococcus pneumoniae", "SPECIES"
        ncbi_rows, bv_rows = stub_records()
    elif a.from_tables:
        taxid, name, rank = (a.taxon or ""), (a.species or ""), ("SPECIES" if a.species else "")
        ncbi_rows, bv_rows = read_tsv(a.from_tables[0]), read_tsv(a.from_tables[1])
    else:
        taxid, name, rank = resolve_taxon(a.species or a.taxon)
        print(f"[discover] target: {name} (taxid {taxid}, rank {rank})", file=sys.stderr, flush=True)
        ncbi_rows = fetch_ncbi_taxon(taxid) if "ncbi" in sources else []
        bv_rows = fetch_bvbrc_taxon(taxid, a.bvbrc_page) if "bvbrc" in sources else []
        known = {acc_parts(r["accession"])[1] for r in ncbi_rows if acc_parts(r["accession"])}
        bv_only = sorted({r["assembly_accession"] for r in bv_rows if usable_bvbrc(r)
                          and acc_parts(r["assembly_accession"])[1] not in known})
        if bv_only and not a.no_accession_lookup:
            print(f"[discover] looking up {len(bv_only)} BV-BRC-only accessions at NCBI", file=sys.stderr, flush=True)
            ncbi_rows += lookup_ncbi_accessions(bv_only)
    target_species = name if rank == "SPECIES" else (normalise_species(name) if rank in
                                                       ("SUBSPECIES", "STRAIN", "SEROTYPE", "SEROGROUP", "NO_RANK") and name else None)

    thr = {k: getattr(a, k) for k in DEFAULT_THRESHOLDS if k != "allow_atypical"}
    thr["allow_atypical"] = a.allow_atypical
    try:
        levels = parse_levels(a.assembly_levels)
    except ValueError as e:
        sys.exit(f"--assembly-levels: {e}")
    sel = dict(min_tier=a.min_tier, include_unassessed=truthy(a.include_unassessed), max_genomes=a.max_genomes,
               seed=a.seed, include_suppressed=a.include_suppressed, project_max=a.project_max,
               project_balance=truthy(a.project_balance), oldest_frac=a.oldest_frac, assembly_levels=levels)
    assembly_only = [x.strip() for x in a.assembly_only_projects.split(",") if x.strip()]
    lookup = None
    if a.run_studies_table:
        cached = read_run_studies(a.run_studies_table)
        lookup = lambda bss: {b: cached[b] for b in bss if b in cached}
    elif truthy(a.resolve_run_studies):
        lookup = (lambda bss: {b: STUB_RUN_STUDIES[b] for b in bss if b in STUB_RUN_STUDIES}) if a.stub else fetch_run_studies
    if a.stub and "ncbi" not in sources:
        ncbi_rows, bv_rows = [], []
    cands, why, run_studies = finalise(group_assemblies(ncbi_rows, bv_rows), target_species, thr, sel,
                                       assembly_only, lookup, atb_rows)

    write_tsv(os.path.join(a.outdir, "candidates.tsv"), CAND_COLS, cands)
    write_tsv(os.path.join(a.outdir, "ncbi_reports.tsv"), NCBI_REPORT_COLS, sorted(ncbi_rows, key=lambda r: r["accession"]))
    write_tsv(os.path.join(a.outdir, "bvbrc_genomes.tsv"), BV_FIELDS,
              sorted(bv_rows, key=lambda r: (r.get("assembly_accession", ""), r.get("genome_id", ""))))
    if lookup is not None:
        write_tsv(os.path.join(a.outdir, "run_studies.tsv"), ["biosample", "study_accessions"],
                  [{"biosample": b, "study_accessions": ";".join(v)} for b, v in sorted(run_studies.items())])
    chosen = [c["accession"] for c in cands if c["selected"] == "true"]
    with open(os.path.join(a.outdir, "selected_accessions.txt"), "w") as fh:
        fh.write("".join(c["accession"] + "\n" for c in cands if c["selected"] == "true" and not is_atb(c)))
    if "atb" in sources:
        write_tsv(os.path.join(a.outdir, "selected_atb.tsv"), ["sample", "url"],
                  [{"sample": c["accession"], "url": c["_url"]} for c in cands if c["selected"] == "true" and is_atb(c)])
    runtime = time.time() - t0
    meta = {"target": name, "taxid": taxid, "rank": rank, "species_rule": target_species or "(off: not species rank)",
            "mode": "stub" if a.stub else ("from_tables" if a.from_tables else "live"),
            "sources": ",".join(sorted(sources)), "min_tier": a.min_tier, "include_unassessed": tf(sel["include_unassessed"]),
            "include_suppressed": tf(a.include_suppressed), "allow_atypical": tf(a.allow_atypical),
            "assembly_levels": ",".join(sorted(levels)) if levels else "all",
            "max_genomes": a.max_genomes, "seed": a.seed, "project_max": a.project_max,
            "project_balance": tf(sel["project_balance"]), "resolve_run_studies": tf(lookup is not None),
            "assembly_only_projects": ",".join(assembly_only), "runtime_s": f"{runtime:.1f}"}
    lines = summary_lines(meta, ncbi_rows, bv_rows, cands, why)
    with open(os.path.join(a.outdir, "discover_summary.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    prov = dict(meta, date_utc=dt.datetime.now(dt.timezone.utc).isoformat(), ncbi_api=fg.API, bvbrc_api=fg.BV_API,
                thresholds=thr, script_sha256=file_sha256(__file__))
    with open(os.path.join(a.outdir, "discover_provenance.json"), "w") as fh:
        json.dump(prov, fh, indent=2, default=str)
    print("\n".join(lines))
    if not chosen and not a.allow_empty:
        sys.exit("[discover] no assembly selected - relax --assembly-levels / --min-tier / --include-unassessed "
                 "or check the species name")


if __name__ == "__main__":
    main()
