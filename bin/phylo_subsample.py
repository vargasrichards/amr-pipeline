#!/usr/bin/env python3
"""
phylo_subsample.py - choose the genomes of each lineage cluster that go into a ClonalFrame2 run.

ClonalFrame2 is a Bayesian MCMC over trees, so one run is limited to a few dozen genomes. This script takes the
cluster membership written by make_clusters.py and keeps at most --max-size genomes per cluster.

Selection, reproducible for a given --seed (hashed with the cluster id, so adding a cluster does not change the
others):
  - the cluster reference (is_reference = 1) is always kept;
  - with --by-project, the remaining slots are shared equally between sample projects (water-filling, as in
    discover_assemblies.balance_allocate), so one large study cannot fill a run; the draw within a project is random;
  - otherwise the remaining slots are a plain random sample of the cluster.
Clusters with fewer than --min-size members are not run (status skipped_n<min>).

Inputs : --membership membership.csv (sample, cluster, is_reference) from make_clusters.py,
         optional --candidates discover/candidates.tsv for sample_project (--by-project).
Outputs: phylo_membership.csv (sample, cluster, is_reference), phylo_clusters.tsv
         (cluster, n_total, n_used, subsampled, reference, n_projects, status).
"""
import argparse, csv, random, sys
from collections import defaultdict


def read_table(path, delim=","):
    """Delimited file -> list of dicts (all values stripped strings)."""
    with open(path, newline="") as fh:
        return [{k: (v or "").strip() for k, v in r.items()} for r in csv.DictReader(fh, delimiter=delim)]


def balanced_sample(members, projects, n, rng):
    """`n` of `members`, shared as equally as possible between sample projects (water-filling).

    projects: {sample: project}; a sample without a project is its own project. Random within a project.
    Returns a sorted list; n >= len(members) keeps everything.
    """
    if n >= len(members):
        return sorted(members)
    groups = defaultdict(list)
    for s in sorted(members):
        groups[projects.get(s) or "unknown:" + s].append(s)
    alloc, left, todo = {}, n, sorted(groups, key=lambda g: (len(groups[g]), g))
    while todo:
        share = left // len(todo)
        small = [g for g in todo if len(groups[g]) <= share]
        if not small:
            break
        for g in small:
            alloc[g] = len(groups[g])
            left -= alloc[g]
        todo = [g for g in todo if g not in small]
    if todo:
        share, extra = divmod(left, len(todo))
        lucky = set(rng.sample(sorted(todo), extra))
        for g in todo:
            alloc[g] = share + (g in lucky)
    out = []
    for g, k in alloc.items():
        out += sorted(rng.sample(sorted(groups[g]), k)) if k < len(groups[g]) else groups[g]
    return sorted(out)


def subsample(rows, max_size=50, min_size=10, seed=42, projects=None):
    """Membership rows -> (kept rows, per-cluster summary rows). Pure function."""
    projects = projects or {}
    by_cluster = defaultdict(list)
    for r in rows:
        if r.get("cluster"):
            by_cluster[r["cluster"]].append(r)
    kept, summary = [], []
    key = lambda s: projects.get(s) or "unknown:" + s
    for c in sorted(by_cluster):
        members = sorted({r["sample"] for r in by_cluster[c]})
        refs = [r["sample"] for r in by_cluster[c] if str(r.get("is_reference")) in ("1", "true", "True")]
        ref = refs[0] if refs else members[0]
        if len(members) < min_size:
            summary.append(dict(cluster=c, n_total=len(members), n_used=0, subsampled="no", reference="",
                                n_projects=len({key(s) for s in members}), status="skipped_n<%d" % min_size))
            continue
        rng = random.Random("%d:%s" % (seed, c))
        if len(members) > max_size:
            rest = [m for m in members if m != ref]
            used = sorted([ref] + (balanced_sample(rest, projects, max_size - 1, rng) if projects
                                   else sorted(rng.sample(rest, max_size - 1))))
            sub = "yes"
        else:
            used, sub = members, "no"
        kept += [dict(sample=m, cluster=c, is_reference=1 if m == ref else 0) for m in used]
        summary.append(dict(cluster=c, n_total=len(members), n_used=len(used), subsampled=sub, reference=ref,
                            n_projects=len({key(s) for s in used}), status="run"))
    return kept, summary


def write(path, cols, rows, delim=","):
    """Write rows as a delimited file with a header."""
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter=delim, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--membership", required=True, help="membership.csv from make_clusters.py")
    p.add_argument("--candidates", help="discover/candidates.tsv: sample_project per genome (--by-project)")
    p.add_argument("--max-size", type=int, default=50)
    p.add_argument("--min-size", type=int, default=10)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--by-project", default="false", help="true/false: share the slots between sample projects")
    a = p.parse_args(argv)
    projects = {}
    if str(a.by_project).lower() in ("true", "1", "yes") and a.candidates:
        for r in read_table(a.candidates, "\t"):
            if r.get("sample_project"):
                projects[r["accession"]] = r["sample_project"]
    kept, summary = subsample(read_table(a.membership), a.max_size, a.min_size, a.seed, projects)
    write("phylo_membership.csv", ["sample", "cluster", "is_reference"], kept)
    write("phylo_clusters.tsv", ["cluster", "n_total", "n_used", "subsampled", "reference", "n_projects", "status"],
          summary, "\t")
    run = [s for s in summary if s["status"] == "run"]
    print("[phylo] %d clusters to run (%d genomes), %d skipped"
          % (len(run), sum(s["n_used"] for s in run), len(summary) - len(run)), file=sys.stderr)


if __name__ == "__main__":
    main()
