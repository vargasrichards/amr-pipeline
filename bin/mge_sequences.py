#!/usr/bin/env python3
"""
mge_sequences.py - geNomad element sequences of every genome, one FASTA per clustering group (stdlib only).

Inputs
  --per-genome DIR    GENOMAD per-genome directories: DIR/<sample>/<sample>_summary/<sample>_{plasmid,virus}.fna(.gz)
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
import glob
import gzip
import os
import sys

GROUP = {"plasmid": "plasmid", "virus": "virus", "provirus": "virus"}


def read_fasta(path):
    """(header first word, sequence) records of a FASTA file, gzipped or not."""
    op = gzip.open if path.endswith(".gz") else open
    name, seq = None, []
    with op(path, "rt") as fh:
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


def summary_fasta(per_genome, sample, kind):
    """Path of <sample>_<kind>.fna(.gz) in the sample's summary directory, or None."""
    for pat in (f"{sample}/{sample}_summary/{sample}_{kind}.fna.gz", f"{sample}/{sample}_summary/{sample}_{kind}.fna",
                f"{sample}/*_summary/*_{kind}.fna.gz", f"{sample}/*_summary/*_{kind}.fna"):
        hit = sorted(glob.glob(os.path.join(per_genome, pat)))
        if hit:
            return hit[0]
    return None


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
    with open(os.path.join(a.outdir, "mge_ids.tsv"), "w", newline="") as idf:
        w = csv.writer(idf, delimiter="\t", lineterminator="\n")
        w.writerow(["seq_id", "sample", "element_id", "element_class", "group", "length"])
        for s in samples:
            for kind in ("plasmid", "virus"):
                path = summary_fasta(a.per_genome, s, kind)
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
