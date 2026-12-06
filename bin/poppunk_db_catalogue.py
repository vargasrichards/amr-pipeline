#!/usr/bin/env python3
"""
poppunk_db_catalogue.py - build assets/poppunk_db_catalogue.tsv from the PopPUNK database page
(https://www.bacpop.org/poppunk-databases/, "Standard databases" table).

One row per species x database version x flavour:
  refs = reference-only database (small; enough for poppunk_assign, the pipeline default)
  full = all-genomes database (needed only for poppunk_visualise / within-strain subclustering)
Columns: species, species_key, version, n_isolates, flavour, url, size_bytes, last_modified,
         external_clusters_url, external_clusters_note, status
`status` is the HTTP result of a HEAD request (--check), e.g. 200 or 404 (dead link on the page).

Usage
  poppunk_db_catalogue.py --out assets/poppunk_db_catalogue.tsv            # parse the page
  poppunk_db_catalogue.py --out assets/poppunk_db_catalogue.tsv --check    # + HEAD every URL (size, date)
  poppunk_db_catalogue.py --html saved_page.html --out x.tsv               # offline, from a saved page
Standard library only.
"""
import argparse, csv, html, re, sys, time, urllib.request

PAGE = "https://www.bacpop.org/poppunk-databases/"
COLS = ["species", "species_key", "version", "n_isolates", "flavour", "url", "size_bytes", "last_modified",
        "external_clusters_url", "external_clusters_note", "status"]


def species_key(s):
    """Same rule as speciesKey() in main.nf: non-alphanumeric runs -> '_'."""
    return re.sub(r"^_+|_+$", "", re.sub(r"[^A-Za-z0-9]+", "_", s or "")) or "unknown"


def _text(cell):
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", "", cell))).strip()


def _href(cell):
    m = re.search(r'href\s*=\s*"?([^"\s>]+)', cell)
    return html.unescape(m.group(1)) if m else ""


def parse(page):
    """Rows of the 'Standard databases' table (7 cells: species, version, isolates, links, refs, full, external)."""
    out = []
    for tr in re.findall(r"<tr.*?</tr>", page, flags=re.S):
        cells = re.findall(r"<td[^>]*>(.*?)</td>", tr, flags=re.S)
        if len(cells) < 7:
            continue
        sp, ver, n = _text(cells[0]), _text(cells[1]), _text(cells[2])
        ext_url, ext_txt = _href(cells[6]), _text(cells[6])
        ext_csv = ext_url if ext_url.lower().endswith(".csv") else ""
        note = "" if ext_csv or not ext_txt else f"{ext_txt} (bundled in the database or not provided as a file)"
        for flavour, cell in (("refs", cells[4]), ("full", cells[5])):
            url = _href(cell)
            if url:
                out.append(dict(species=sp, species_key=species_key(sp), version=ver, n_isolates=n, flavour=flavour,
                                url=url, size_bytes="", last_modified="", external_clusters_url=ext_csv,
                                external_clusters_note=note, status=""))
    return out


def head(url, tries=4):
    """(status, size, last_modified) via HEAD, retrying transient errors."""
    for i in range(tries):
        try:
            r = urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60)
            return str(r.status), r.headers.get("Content-Length", ""), r.headers.get("Last-Modified", "")
        except urllib.error.HTTPError as e:
            if e.code < 500:
                return str(e.code), "", ""
            err = str(e.code)
        except Exception as e:  # noqa: BLE001 - network errors of any kind are retried
            err = type(e).__name__
        time.sleep(2 * (i + 1))
    return err, "", ""


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--html", help="parse this saved copy of the page instead of downloading it")
    ap.add_argument("--check", action="store_true", help="HEAD every database URL (size, last-modified, status)")
    a = ap.parse_args(argv)
    page = open(a.html, encoding="utf-8").read() if a.html else \
        urllib.request.urlopen(PAGE, timeout=60).read().decode("utf-8", "replace")
    rows = parse(page)
    if not rows:
        sys.exit("[poppunk_db_catalogue] no database rows found - has the page layout changed?")
    if a.check:
        for r in rows:
            r["status"], r["size_bytes"], r["last_modified"] = head(r["url"])
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    dead = [f"{r['species']} {r['version']} {r['flavour']} ({r['status']})" for r in rows if r["status"] not in ("", "200")]
    print(f"[poppunk_db_catalogue] {len(rows)} databases, {len({r['species_key'] for r in rows})} species -> {a.out}")
    if dead:
        print("[poppunk_db_catalogue] not downloadable: " + "; ".join(dead))


if __name__ == "__main__":
    main()
