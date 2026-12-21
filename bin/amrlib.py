#!/usr/bin/env python3
"""Shared helpers for the annotation collation scripts (standard library only).

Used by collate_amrfinder.py, collate_rgi.py, collate_genomad.py, amr_locations.py and compare_tools.py.
It implements the conventions of docs/CONTRACT.md:

* TSV I/O: tab-separated, one header, empty string for missing values (never NA/None/-), booleans true/false,
  `;`-separated lists without spaces.  Inputs may be gzipped; stray carriage returns are stripped
  (RGI writes `\\r` at the end of its header line).
* Batch archives: the annotation tasks write one uncompressed tar per batch (`<tool>_<species>_b<NNNNN>.tar`)
  instead of one file (or folder) per genome.  list_files() and list_tree() see the members of every `*.tar` in a
  directory as if they were files there, addressed as `<archive>::<member>`; open_text()/open_binary() read them
  in place (no extraction, so no per-genome files are ever written to disk).
* gene_key: tool name -> alias (assets/gene_aliases.tsv) -> lower case alphanumerics only; point-mutation
  suffixes (`parC_S79F` -> `parc`) and organism prefixes of CARD variant models are removed first.
* drug classes: tool class strings -> harmonised labels via assets/drug_class_map.tsv.
* intrinsic genes: assets/intrinsic_genes.tsv (species, tool, gene_regex).
* presence matrices, class presence and per-genome summaries written from a standardised hits table.
"""
import csv
import gzip
import io
import os
import re
import atexit
import sys
import tarfile

# ----------------------------------------------------------------------------------------------- constants
HITS_COLS = ["sample", "tool", "gene", "gene_key", "drug_class", "tool_class", "mechanism", "scope", "contig",
             "start", "end", "strand", "identity", "coverage", "evidence", "passes_filter", "filter_reason"]
SUMMARY_COLS = ["sample", "n_hits", "n_genes", "n_classes", "classes", "genes", "multidrug_3plus"]
CLASS_ORDER = ["aminoglycoside", "beta-lactam", "carbapenem", "cephalosporin", "colistin", "fosfomycin",
               "fusidic-acid", "glycopeptide", "lincosamide", "macrolide", "mupirocin", "nitrofuran",
               "oxazolidinone", "phenicol", "pleuromutilin", "quinolone", "rifamycin", "streptogramin",
               "streptothricin", "sulfonamide", "tetracycline", "trimethoprim", "efflux-multidrug", "other"]
# classes merged into one group when counting towards multidrug_3plus
MDR_GROUPS = {"macrolide": "MLS", "lincosamide": "MLS", "streptogramin": "MLS",
              "beta-lactam": "beta-lactam", "carbapenem": "beta-lactam", "cephalosporin": "beta-lactam"}
MDR_EXCLUDE = {"efflux-multidrug"}  # a single multidrug efflux pump does not make a genome multidrug-resistant
# Calls that an AMRrules rule calls susceptible are excluded from the count as well (write_hit_outputs)
MISSING = {"", "na", "nan", "none", "null", "n/a"}  # "-" is a real strand value; tools do not use it for NA


# ----------------------------------------------------------------------------------------------- I/O
ARCHIVE_SUFFIXES = (".tar",)
MEMBER_SEP = "::"
_TARS = {}            # archive path -> open TarFile (small LRU: archives are read batch by batch)
_TARS_MAX = 16


def is_member(path):
    """True for an `<archive>::<member>` address (see list_files)."""
    return MEMBER_SEP in str(path)


def close_archives():
    """Close every cached batch archive (also run at exit)."""
    while _TARS:
        _TARS.pop(next(iter(_TARS))).close()


atexit.register(close_archives)


def _tar(path):
    """Open TarFile for an archive path, cached (least recently used closed beyond _TARS_MAX)."""
    tf = _TARS.pop(path, None)
    if tf is None:
        tf = tarfile.open(path, "r:")           # uncompressed: members are read by seeking, not streaming
        while len(_TARS) >= _TARS_MAX:
            _TARS.pop(next(iter(_TARS))).close()
    _TARS[path] = tf
    return tf


def open_binary(path):
    """Open a file or an `<archive>::<member>` for binary reading (gzip is NOT undone)."""
    path = str(path)
    if is_member(path):
        arc, member = path.split(MEMBER_SEP, 1)
        fh = _tar(arc).extractfile(member)
        if fh is None:
            raise FileNotFoundError(path)
        return fh
    return open(path, "rb")


def open_text(path):
    """Open a plain or gzipped text file, or an archive member, for reading (UTF-8, universal newlines)."""
    path = str(path)
    if is_member(path) or path.endswith(".gz"):
        raw = open_binary(path)
        if path.endswith(".gz"):
            raw = gzip.GzipFile(fileobj=raw, mode="rb")
        return io.TextIOWrapper(raw, encoding="utf-8", newline="")
    return open(path, encoding="utf-8", newline="")


def _archives(directory):
    """Sorted batch archives directly in `directory`."""
    return sorted(os.path.join(directory, f) for f in os.listdir(directory) if f.endswith(ARCHIVE_SUFFIXES))


def list_tree(directory):
    """Every regular file below `directory`, recursively, and every member of the `*.tar` archives directly in it:
    sorted list of (relative path, readable path).  A member's relative path is its name in the archive, so an
    archive of `<sample>/<sample>_summary/...` folders lists exactly like the unpacked folders would."""
    if not directory or not os.path.isdir(directory):
        return []
    out = []
    for root, _dirs, files in os.walk(directory, followlinks=True):
        for f in files:
            full = os.path.join(root, f)
            if root == str(directory).rstrip("/") and f.endswith(ARCHIVE_SUFFIXES):
                continue
            out.append((os.path.relpath(full, directory), full))
    for arc in _archives(directory):
        for m in _tar(arc).getmembers():
            if m.isfile():
                name = m.name[2:] if m.name.startswith("./") else m.name
                out.append((name, arc + MEMBER_SEP + m.name))
    return sorted(out)


def read_tsv(path):
    """Read a TSV with a header into a list of dicts; strips '\\r' and treats '#' header prefixes as part of the name."""
    with open_text(path) as fh:
        lines = [ln.rstrip("\r\n").replace("\r", "") for ln in fh]
    lines = [ln for ln in lines if ln.strip()]
    if not lines:
        return []
    header = [h.strip() for h in lines[0].lstrip("#").split("\t")]
    out = []
    for ln in lines[1:]:
        vals = ln.split("\t")
        vals += [""] * (len(header) - len(vals))
        out.append(dict(zip(header, vals)))
    return out


def clean(v):
    """Return the contract string for a value: '' for missing, 'true'/'false' for booleans."""
    if v is None:
        return ""
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, float):
        if v != v:
            return ""
        return f"{v:.6g}" if abs(v) < 1e6 else str(int(v))
    s = str(v).strip()
    return "" if s.lower() in MISSING else s.replace("\t", " ")


def write_tsv(path, header, rows):
    """Write rows (dicts or sequences) to a contract TSV with the given header order."""
    d = os.path.dirname(path)
    if d:
        os.makedirs(d, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            vals = [r.get(h, "") for h in header] if isinstance(r, dict) else list(r)
            fh.write("\t".join(clean(v) for v in vals) + "\n")


def num(v, default=None):
    """Parse a float or return `default`."""
    try:
        x = float(str(v).strip())
        return x if x == x else default
    except (TypeError, ValueError):
        return default


def ordered_coords(start, end):
    """(start, end) as 1-based inclusive with start <= end (RGI reports minus-strand rRNA hits as end..start)."""
    a, b = num(start), num(end)
    if a is None or b is None:
        return clean(start), clean(end)
    return int(min(a, b)), int(max(a, b))


def sample_from_path(path, suffixes):
    """Sample name = file (or archive member) basename with the first matching suffix removed."""
    b = os.path.basename(str(path).split(MEMBER_SEP)[-1])
    for s in suffixes:
        if b.endswith(s):
            return b[: -len(s)]
    return b


def list_files(directory, suffixes):
    """Sorted files in `directory` (non-recursive, symlinks followed) whose name ends with any suffix, followed by
    the members of the batch archives (`*.tar`) in `directory` whose base name ends with any suffix, as
    `<archive>::<member>` addresses."""
    if not directory or not os.path.isdir(directory):
        return []
    suffixes = tuple(suffixes)
    plain = sorted(os.path.join(directory, f) for f in os.listdir(directory)
                   if f.endswith(suffixes) and not f.endswith(ARCHIVE_SUFFIXES))
    members = [arc + MEMBER_SEP + m.name for arc in _archives(directory) for m in _tar(arc).getmembers()
               if m.isfile() and os.path.basename(m.name).endswith(suffixes)]
    return plain + members


def load_samples(path):
    """Ordered {sample: species} from qc_pass.tsv (columns sample, species[, species_key]); {} if path is None."""
    if not path:
        return {}
    out = {}
    for r in read_tsv(path):
        s = (r.get("sample") or r.get("accession") or "").strip()
        if s:
            out[s] = (r.get("species") or "").strip()
    return out


def log(msg):
    """Print a progress message to stderr."""
    print(msg, file=sys.stderr, flush=True)


# ----------------------------------------------------------------------------------------------- gene keys
def norm_key(name):
    """Lower case with every non-alphanumeric character removed (contract gene_key normalisation)."""
    return re.sub(r"[^a-z0-9]", "", str(name).lower())


_ORGANISM_PREFIX = re.compile(r"^[A-Z][a-z]+ (?:[a-z]+ )?(?:subsp\. \S+ )?(?:serovar \S+ )?")
_VARIANT_TAIL = re.compile(r" (?:conferring|with|mutations?|mutants?|mutant|variant|that|confer|resistant)\b.*$")


def variant_base_name(name):
    """Gene name of a CARD variant/rRNA/overexpression model.

    'Streptococcus pneumoniae parC conferring resistance to fluoroquinolones' -> 'parC';
    'Clostridioides difficile 23S rRNA with mutation ...' -> '23S'; 'Escherichia coli GlpT with mutation ...' -> 'GlpT'.
    """
    n = _VARIANT_TAIL.sub("", str(name))
    n = _ORGANISM_PREFIX.sub("", n) if len(n.split()) > 1 else n
    return n.split()[0] if n.split() else n


def strip_point_suffix(symbol):
    """AMRFinderPlus POINT symbol -> gene ('parC_S79F' -> 'parC', '23S_A2059G' -> '23S')."""
    return str(symbol).split("_")[0]


class GeneKeyer:
    """Map tool gene names to shared gene keys using assets/gene_aliases.tsv (tool, pattern, gene_key).

    The first row whose `tool` is the given tool or 'any' and whose regex fully matches the name wins; its
    gene_key (back-references allowed) is then normalised.  Names without an alias are just normalised.
    """

    def __init__(self, path=None):
        self.rules = []
        if path:
            for r in read_tsv(path):
                pat = (r.get("pattern") or "").strip()
                if pat:
                    self.rules.append(((r.get("tool") or "any").strip(), re.compile(pat), r.get("gene_key", "")))

    def key(self, tool, name, mechanism="gene"):
        """Return the gene_key for `name` reported by `tool` with the given mechanism."""
        base = str(name).strip()
        if mechanism == "point" and tool == "AMRFinderPlus":
            base = strip_point_suffix(base)
        elif mechanism in ("point", "rrna") and tool == "RGI":
            base = variant_base_name(base)
        for t, rx, repl in self.rules:
            if t in (tool, "any"):
                m = rx.fullmatch(base)
                if m:
                    return norm_key(m.expand(repl))
        return norm_key(base)


# ----------------------------------------------------------------------------------------------- drug classes
def class_sort(classes):
    """Sort harmonised class labels in contract order (unknown labels last, alphabetically)."""
    rank = {c: i for i, c in enumerate(CLASS_ORDER)}
    return sorted(set(classes), key=lambda c: (rank.get(c, len(rank)), c))


class ClassMapper:
    """Map tool class strings to harmonised drug classes using assets/drug_class_map.tsv.

    Columns: tool, field (class | subclass | antibiotic | gene), token, drug_class (';'-list, may be empty = ignore).
    Tokens are matched case-insensitively; a token starting with 're:' is a regular expression (full match).
    Unknown `class` tokens become 'other' and are recorded in `self.unknown`; unknown subclass/antibiotic/gene
    tokens are ignored.  'other' is dropped when the hit also maps to a specific class.
    """

    def __init__(self, path):
        self.exact, self.regex, self.unknown = {}, [], {}
        for r in read_tsv(path):
            tool, field, tok = r["tool"].strip(), r["field"].strip(), r["token"].strip()
            labels = [x for x in r.get("drug_class", "").split(";") if x]
            if tok.startswith("re:"):
                self.regex.append((tool, field, re.compile(tok[3:], re.I), labels))
            else:
                self.exact[(tool, field, tok.lower())] = labels

    def _lookup(self, tool, field, token):
        t = token.strip().lower()
        for tl in (tool, "any"):
            if (tl, field, t) in self.exact:
                return self.exact[(tl, field, t)]
        for tl, f, rx, labels in self.regex:
            if tl in (tool, "any") and f == field and rx.fullmatch(t):
                return labels
        return None

    def map(self, tool, fields):
        """fields: list of (field, raw_string, separator_regex). Returns a contract-ordered list of labels."""
        out = set()
        for field, raw, sep in fields:
            for tok in re.split(sep, raw or ""):
                if not tok.strip() or tok.strip().lower() in MISSING:
                    continue
                labels = self._lookup(tool, field, tok)
                if labels is None:
                    if field == "class":
                        self.unknown[(tool, tok.strip())] = self.unknown.get((tool, tok.strip()), 0) + 1
                        out.add("other")
                    continue
                out.update(labels)
        if len(out) > 1:
            out.discard("other")
        return class_sort(out)


def mdr_count(classes):
    """Number of classes for multidrug_3plus: MLS counted once, beta-lactam subclasses counted once."""
    return len({MDR_GROUPS.get(c, c) for c in classes if c not in MDR_EXCLUDE})


# ----------------------------------------------------------------------------------------------- intrinsic genes
def genus_of(species):
    """First word of a species name ('' if none)."""
    return species.split()[0] if species and species.split() else ""


class IntrinsicMatcher:
    """assets/intrinsic_genes.tsv lookup (case-insensitive full match); a row applies when `species` equals the
    genome species, its genus, or '*'."""

    def __init__(self, path=None):
        self.rows = []
        if path:
            for r in read_tsv(path):
                if r.get("gene_regex"):
                    self.rows.append((r["species"].strip().lower(), r["tool"].strip(), re.compile(r["gene_regex"], re.I)))

    def is_intrinsic(self, species, tool, gene):
        """True if `gene` from `tool` is listed as intrinsic for `species`."""
        sp, ge = (species or "").strip().lower(), genus_of(species or "").lower()
        for s, t, rx in self.rows:
            if s in (sp, ge, "*") and t in (tool, "any") and rx.fullmatch(gene.strip()):
                return True
        return False


# ----------------------------------------------------------------------------------------------- outputs
def write_hit_outputs(hits, samples, prefix, outdir):
    """Write <prefix>_hits.tsv, _presence.tsv, _class_presence.tsv and _genome_summary.tsv.

    hits: list of dicts with HITS_COLS; samples: ordered list of every genome (rows of every matrix).
    A hit may carry the extra key `no_resistance` (set by collate_amrfinder.py when every AMRrules rule the call
    matched says clinical category S): it is written and counted like any other hit, but its drug classes do not
    count towards multidrug_3plus, which is therefore a count of classes the genome is predicted resistant to
    wherever AMRrules has a ruleset (docs/MARKERS.md). Keys outside HITS_COLS are not written.
    Returns (n_pass_hits, n_genomes_with_pass_hits).
    """
    write_tsv(os.path.join(outdir, f"{prefix}_hits.tsv"), HITS_COLS, hits)
    passing = [h for h in hits if h["passes_filter"] in (True, "true")]
    genes, by_sample = set(), {s: {"genes": set(), "classes": set(), "mdr_classes": set(), "n": 0} for s in samples}
    for h in passing:
        if h["sample"] not in by_sample:
            continue
        b = by_sample[h["sample"]]
        b["n"] += 1
        b["genes"].add(h["gene"])
        cl = [c for c in h["drug_class"].split(";") if c]
        b["classes"].update(cl)
        if not h.get("no_resistance"):
            b["mdr_classes"].update(cl)
        genes.add(h["gene"])
    gcols = sorted(genes, key=lambda g: (g.lower(), g))
    write_tsv(os.path.join(outdir, f"{prefix}_presence.tsv"), ["sample"] + gcols,
              [[s] + [int(g in by_sample[s]["genes"]) for g in gcols] for s in samples])
    write_tsv(os.path.join(outdir, f"{prefix}_class_presence.tsv"), ["sample"] + CLASS_ORDER,
              [[s] + [int(c in by_sample[s]["classes"]) for c in CLASS_ORDER] for s in samples])
    summ = []
    for s in samples:
        b = by_sample[s]
        cl = class_sort(b["classes"])
        summ.append({"sample": s, "n_hits": b["n"], "n_genes": len(b["genes"]), "n_classes": len(cl),
                     "classes": ";".join(cl), "genes": ";".join(sorted(b["genes"], key=str.lower)),
                     "multidrug_3plus": mdr_count(class_sort(b["mdr_classes"])) >= 3})
    write_tsv(os.path.join(outdir, f"{prefix}_genome_summary.tsv"), SUMMARY_COLS, summ)
    return len(passing), sum(1 for s in samples if by_sample[s]["n"])


def universe(samples_map, seen):
    """Genome universe: qc_pass samples if given (plus a warning for result files outside it), else seen files."""
    if samples_map:
        extra = sorted(set(seen) - set(samples_map))
        if extra:
            log(f"[warn] {len(extra)} result files are not in --samples and are ignored: {extra[:5]}")
        return list(samples_map)
    return sorted(seen)


def cohen_kappa(both, a_only, b_only, neither):
    """Cohen's kappa for two binary raters; None when undefined (expected agreement = 1)."""
    n = both + a_only + b_only + neither
    if n == 0:
        return None
    po = (both + neither) / n
    pe = ((both + a_only) * (both + b_only) + (b_only + neither) * (a_only + neither)) / n ** 2
    return None if pe >= 1 else (po - pe) / (1 - pe)


def copy_version(src_paths, dest):
    """Write the first non-empty version file among src_paths to dest (empty file if none)."""
    txt = ""
    for p in src_paths:
        if p and os.path.exists(p):
            with open_text(p) as fh:
                txt = fh.read()
            if txt.strip():
                break
    with open(dest, "w", encoding="utf-8") as fh:
        fh.write(txt if txt.endswith("\n") or not txt else txt + "\n")
