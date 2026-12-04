#!/usr/bin/env python3
"""
make_dag.py - process-level workflow diagram (Mermaid) from Nextflow's own DAG.

Nextflow writes the full DAG (processes, channels, operators) with
    nextflow run main.nf -c verbose.config -preview -stub -profile local --species X --outdir out -with-dag dag_full.mmd
where verbose.config holds `dag { verbose = true }`.  The verbose DAG is required: the default DAG merges unrelated
channel operations into shared unnamed points, which would create false process-to-process edges (and cycles).
This script keeps only the processes (and the subworkflow boxes around them) and connects process A -> B whenever
data flows from A to B through any chain of channel/operator nodes.  The result is small enough for the README
and is still derived from the pipeline code, so it cannot drift from it (CI regenerates and diffs it).

Usage
  python docs/make_dag.py dag_full.mmd > docs/dag.mmd            # write the simplified diagram
  python docs/make_dag.py dag_full.mmd --readme README.md       # also replace the block between the markers
                                                                 # <!-- dag:start --> and <!-- dag:end -->
  python docs/make_dag.py dag_full.mmd --check docs/dag.mmd     # exit 1 if the committed diagram is stale
"""
import argparse, re, sys
from collections import defaultdict

NODE = re.compile(r'^\s*(v\d+)(\(\["(.*)"\]\)|\["(.*)"\])\s*$')
EDGE = re.compile(r'^\s*(v\d+)\s*-->(?:\|[^|]*\|)?\s*(v\d+)\s*$')
SUB = re.compile(r'^\s*subgraph\s+"(.*)"\s*$')
PROC_NAME = re.compile(r'[A-Z][A-Z0-9_]+')   # verbose DAGs draw operators (branch, join, ...) with the same shape


def parse(text):
    """Mermaid flowchart -> (processes {id: name}, subworkflow {id: name or ''}, edges [(a, b)])."""
    procs, group, edges, stack = {}, {}, [], []
    for line in text.splitlines():
        if (m := SUB.match(line)):
            stack.append(m.group(1).split(" [")[0].strip())
        elif line.strip() == "end" and stack:
            stack.pop()
        elif (m := EDGE.match(line)):
            edges.append((m.group(1), m.group(2)))
        elif (m := NODE.match(line)) and m.group(3) is not None and PROC_NAME.fullmatch(m.group(3)):
            procs[m.group(1)] = m.group(3)                               # (["NAME"]) with an UPPER_CASE name = process
            group[m.group(1)] = stack[-1] if stack else ""
    return procs, group, edges


def collapse(procs, edges):
    """Process-to-process edges: A -> B if B is reachable from A without passing through another process."""
    out = defaultdict(set)
    for a, b in edges:
        out[a].add(b)
    pe = set()
    for p in procs:
        seen, stack = set(), list(out[p])
        while stack:
            n = stack.pop()
            if n in seen:
                continue
            seen.add(n)
            if n in procs:
                if n != p:
                    pe.add((p, n))
                continue                                                   # stop at the next process
            stack.extend(out[n])
    return pe


def render(procs, group, pe):
    """Deterministic Mermaid text (ids renumbered by process name so diffs are stable)."""
    order = sorted(procs, key=lambda v: (group[v], procs[v]))
    ids = {v: f"p{i}" for i, v in enumerate(order)}
    L = ["flowchart TB"]
    for g in sorted({group[v] for v in procs}, key=lambda x: (x != "", x)):
        members = [v for v in order if group[v] == g]
        if g:
            L.append(f'    subgraph {g}')
        for v in members:
            L.append(f'    {ids[v]}(["{procs[v]}"])')
        if g:
            L.append("    end")
    for a, b in sorted(pe, key=lambda e: (ids[e[0]], ids[e[1]])):
        L.append(f"    {ids[a]} --> {ids[b]}")
    return "\n".join(L) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("full_dag", help="Mermaid DAG written by nextflow -with-dag *.mmd")
    ap.add_argument("--readme", help="replace the ```mermaid block between <!-- dag:start --> and <!-- dag:end -->")
    ap.add_argument("--check", help="compare with this committed diagram; exit 1 if different")
    a = ap.parse_args(argv)
    procs, group, edges = parse(open(a.full_dag).read())
    if not procs:
        sys.exit("[make_dag] no process nodes found - is this a Nextflow Mermaid DAG?")
    mmd = render(procs, group, collapse(procs, edges))
    if a.check:
        if open(a.check).read() != mmd:
            sys.exit(f"[make_dag] {a.check} is out of date: regenerate with docs/make_dag.sh")
        print(f"[make_dag] {a.check} is up to date ({len(procs)} processes)")
        return
    if a.readme:
        txt = open(a.readme).read()
        block = "<!-- dag:start -->\n```mermaid\n" + mmd + "```\n<!-- dag:end -->"
        new, n = re.subn(r"<!-- dag:start -->.*?<!-- dag:end -->", lambda _: block, txt, flags=re.S)
        if n != 1:
            sys.exit("[make_dag] README needs exactly one <!-- dag:start --> ... <!-- dag:end --> block")
        open(a.readme, "w").write(new)
    sys.stdout.write(mmd)


if __name__ == "__main__":
    main()
