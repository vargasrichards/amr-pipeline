#!/usr/bin/env python3
"""
mge_sequences.py - geNomad element sequences of every genome, one FASTA per clustering group (stdlib only).

Inputs
  --per-genome DIR    GENOMAD per-genome directories DIR/<sample>/<sample>_summary/<sample>_{plasmid,virus}.fna(.gz),
                      or the GENOMAD batch archives (DIR/*.tar) that hold them (read in place, bin/amrlib.py)
  --elements FILE     genomad/genomad_elements.tsv (CONTRACT): only elements listed there are written
  --min-length INT    shorter elements are not clustered (default 1000 bp)
Outputs (--outdir)
  plasmid.fna         geNomad plasmids
  virus.fna           geNomad viruses and proviruses (one vOTU space, as in MIUViG)
  mge_ids.tsv         seq_id, sample, element_id, element_class, group, length
                      seq_id = M<n>: short, unique and safe for vclust (element ids repeat across genomes and
                      contain '|').

Element ids are geNomad's seq_name, i.e. the first word of the record header in its summary FASTA files.
Proviruses come from <sample>_virus.fna (geNomad writes the excised provirus sequence there).
"""
import argparse
import csv
import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import amrlib as L  # noqa: E402  (bin/amrlib.py: batch archives)

GROUP = {"plasmid": "plasmid", "virus": "virus", "provirus": "virus"}


def read_fasta(path):
    """(header first word, sequence) records of a FASTA file, gzipped or not."""
    name, seq = None, []
    with L.open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = (line[1:].split() or [""])[0], []
            elif name is not None:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def fasta_index(per_genome):
    """{(sample, kind): readable path} of <sample>/<prefix>_summary/<prefix>_<kind>.fna(.gz), from folders or batch
    archives; the sample's own prefix and gzipped files are preferred."""
    idx = {}
    for rel, path in L.list_tree(per_genome):
        parts = rel.split("/")
        if len(parts) != 3 or not parts[1].endswith("_summary"):
            continue
        sample, fname = parts[0], parts[2]
        for kind in ("plasmid", "virus"):
            for gz, suffix in ((0, f"_{kind}.fna.gz"), (1, f"_{kind}.fna")):
                if fname.endswith(suffix):
                    rank = (fname != f"{sample}{suffix}", gz, rel)
                    if (sample, kind) not in idx or rank < idx[(sample, kind)][0]:
                        idx[(sample, kind)] = (rank, path)
    return {k: v[1] for k, v in idx.items()}


def summary_fasta(per_genome, sample, kind, index=None):
    """Path of <sample>_<kind>.fna(.gz) in the sample's summary directory, or None."""
    return (index if index is not None else fasta_index(per_genome)).get((sample, kind))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--per-genome", required=True)
    ap.add_argument("--elements", required=True)
    ap.add_argument("--min-length", type=int, default=1000)
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args(argv)

    wanted = {}       # (sample, element_id) -> element_class
    with open(a.elements, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("element_class") in GROUP:
                wanted[(r["sample"], r["element_id"])] = r["element_class"]
    samples = sorted({s for s, _ in wanted})

    os.makedirs(a.outdir, exist_ok=True)
    out = {g: open(os.path.join(a.outdir, f"{g}.fna"), "w") for g in ("plasmid", "virus")}
    n, short, missing_files, seen = 0, 0, 0, set()
    index = fasta_index(a.per_genome)
    with open(os.path.join(a.outdir, "mge_ids.tsv"), "w", newline="") as idf:
        w = csv.writer(idf, delimiter="\t", lineterminator="\n")
        w.writerow(["seq_id", "sample", "element_id", "element_class", "group", "length"])
        for s in samples:
            for kind in ("plasmid", "virus"):
                path = summary_fasta(a.per_genome, s, kind, index)
                if path is None:
                    missing_files += 1
                    continue
                for name, seq in read_fasta(path):
                    cls = wanted.get((s, name))
                    if cls is None or GROUP[cls] != kind or (s, name) in seen:
                        continue
                    seen.add((s, name))
                    if len(seq) < a.min_length:
                        short += 1
                        continue
                    n += 1
                    sid = f"M{n}"
                    out[kind].write(f">{sid}\n")
                    for i in range(0, len(seq), 80):
                        out[kind].write(seq[i:i + 80] + "\n")
                    w.writerow([sid, s, name, cls, kind, len(seq)])
    for fh in out.values():
        fh.close()
    lost = len(wanted) - len(seen)
    print(f"[mge_sequences] {n} elements written ({short} shorter than {a.min_length} bp skipped); "
          f"{lost} listed elements without a sequence; {missing_files} missing per-genome FASTA files", file=sys.stderr)


if __name__ == "__main__":
    main()
