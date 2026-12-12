#!/usr/bin/env python3
"""Check the '#$' directives recorded by tests/sge/bin/qsub against each task's resources (CI, mock SGE).

For every submitted job: '-pe <penv> <cpus>' matches the task's cpus, h_rt and '-S /bin/bash' are present,
'-R y' is set for multi-core jobs only, and each memory resource is requested per slot
(task memory / cpus, rounded up to MB; h_vmem x vmem factor). Task cpus/memory come from pipeline_info/trace.tsv.
"""
import argparse, csv, math, re, sys
from pathlib import Path


def mem_mb(s):
    v, u = re.fullmatch(r'([\d.]+)\s*([KMGT]?B)', s.strip()).groups()
    return float(v) * {'B': 1 / 2**20, 'KB': 1 / 1024, 'MB': 1, 'GB': 1024, 'TB': 2**20}[u]


ap = argparse.ArgumentParser()
ap.add_argument('directives')
ap.add_argument('trace')
ap.add_argument('--penv', default='smp')
ap.add_argument('--resources', default='tmem,h_vmem')
ap.add_argument('--vmem-factor', type=float, default=1.0)
ap.add_argument('--require', default='', help='comma list of strings every job script must carry')
a = ap.parse_args()

jobs, cur = {}, None
for line in Path(a.directives).read_text().splitlines():
    if line.startswith('### job '):
        _, _, _, wd = line.split(' ', 3)
        cur = jobs.setdefault(wd, [])
    else:
        cur.append(line[2:].strip())
trace = {r['workdir']: r for r in csv.DictReader(open(a.trace), delimiter='\t')}
want = [r for r in a.resources.split(',') if r]
errors, n = [], 0
for wd, d in jobs.items():
    t = trace.get(wd)
    if t is None:
        errors.append(f'{wd}: not in trace')
        continue
    n += 1
    cpus, text, name = int(t['cpus']), ' '.join(d), t['name']
    pe = re.search(r'-pe (\S+) (\d+)', text)
    if not pe or pe.group(1) != a.penv or int(pe.group(2)) != cpus:
        errors.append(f'{name}: -pe {pe.groups() if pe else None}, expected {a.penv} {cpus}')
    if not re.search(r'-l h_rt=\d+:\d\d:\d\d', text):
        errors.append(f'{name}: no h_rt')
    if '-S /bin/bash' not in text:
        errors.append(f'{name}: no -S /bin/bash')
    if (cpus > 1) != ('-R y' in text):
        errors.append(f'{name}: -R y must be set iff cpus > 1')
    per = math.ceil(mem_mb(t['memory']) / cpus)
    for r in want:
        exp = math.ceil(per * a.vmem_factor) if r == 'h_vmem' else per
        got = re.findall(rf'\b{r}=(\d+)M', text)
        if not got or int(got[-1]) != exp:          # SGE: the last request of a resource wins
            errors.append(f'{name}: {r}={got}, expected {exp}M (memory {t["memory"]}, cpus {cpus})')
    for s in filter(None, a.require.split(',')):
        if s not in text:
            errors.append(f'{name}: missing {s!r}')
print(f'{n} SGE jobs checked, {len(errors)} problems')
for e in errors[:50]:
    print('  ' + e)
sys.exit(1 if errors or n == 0 else 0)
