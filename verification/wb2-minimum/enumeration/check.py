#!/usr/bin/env python3
"""Check a run of the enumerations: the logs in logs/ or those of a new run.

  python3 check.py [DIR]      DIR (default: logs/) holds jobs.txt, <mode>-<part>.log, C-<file>.<chunk>.out and, for a
                              new run, the outputs T-<j>.bin of mode T (not kept in logs/; ../data/T116.bin has them)

T: exactly the parts 0..255 of 256 (R = 116, K = 8), each with 'done T' and 'exit 0' and the same prefix count; the records
   (code << 8 | norm) of all parts, sorted, have the SHA-256 below, which is that of ../data/T116.bin.
N: exactly the parts 0..31 of 32 (R = 232, K = 8), each with 'done N ... found=0': M' has no non-zero vector of b <= 232.
C: for every file of ../data/targets the chunks 000, 001, ... without a gap; keys and radii are those of the targets, line
   by line; no target of L112.03-14 has a hit, and the control has its one hit (norm 120, on the last of its 496 targets).
"""
import glob
import gzip
import hashlib
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'logs')
DATA = os.path.join(HERE, '../data')
SHA = 'af540dc9ebc87bfa8ba59ee139c89240a24a2c298d1c58e03948ba5adf58e17a'
PARTS = {'T': dict(R='116', K='8', J='256'), 'N': dict(R='232', K='8', J='32')}
failed = []


def need(cond, what):
    if not cond:
        failed.append(what)
        print('FAIL', what)


jobs = [l.split() for l in open(os.path.join(OUT, 'jobs.txt')) if l.strip()]
for mode, p in PARTS.items():
    need(sorted(int(a) for m, a in jobs if m == mode) == list(range(int(p['J']))), f"{mode}: the parts are 0..{int(p['J']) - 1}")
prefixes, found = {'T': set(), 'N': set()}, {'T': {}, 'N': {}}
for m, a in jobs:
    log = [l for l in open(os.path.join(OUT, f'{m}-{a}.log')).read().split('\n') if l]
    if log[-1] != 'exit 0' or not log[-2].startswith(f'done {m}'):
        need(False, f'{m}-{a} is complete')
        continue
    d = dict(x.split('=') for x in log[-2].split()[2:])
    if m in PARTS:
        need(all(d.get(k) == v for k, v in dict(PARTS[m], j=a).items()), f'{m}-{a}: parameters')
        prefixes[m].add(d['prefixes'])
        found[m][a] = int(d['found'])
need(all(len(v) == 1 for v in prefixes.values()), 'the parts of a run have one prefix count')
need(not any(found['N'].values()), 'N: nothing found')
print('N:', len(found['N']), 'parts,', sum(found['N'].values()), 'vectors; prefixes', *prefixes['N'])

new = [os.path.join(OUT, f'T-{a}.bin') for a in found['T']]
if all(map(os.path.exists, new)):
    parts = [np.fromfile(f, dtype='<u8') for f in new]
    need([len(p) for p in parts] == list(found['T'].values()), 'T: the outputs have the lengths in the logs')
    records, source = np.sort(np.concatenate(parts)), 'outputs of the parts'
else:
    records, source = np.fromfile(os.path.join(DATA, 'T116.bin'), dtype='<u8'), '../data/T116.bin'
need(hashlib.sha256(records.astype('<u8').tobytes()).hexdigest() == SHA, 'T: SHA-256 of the sorted records')
need(len(records) == sum(found['T'].values()), 'T: number of records')
print('T:', len(found['T']), 'parts,', sum(found['T'].values()), 'records; prefixes', *prefixes['T'], f'({source})')

targets = {os.path.basename(f)[:-7]: [l.split()[:2] for l in gzip.open(f, 'rt')] for f in glob.glob(os.path.join(DATA, 'targets/*.txt.gz'))}
chunks = {}
for m, a in jobs:
    if m == 'C':
        name, k = a.rsplit('.', 1)
        chunks.setdefault(name, {})[int(k)] = [l.split() for l in open(os.path.join(OUT, f'C-{a}.out')) if l.strip()]
need(set(chunks) == set(targets), 'C: the files run are the target files')
for name in sorted(chunks):
    need(sorted(chunks[name]) == list(range(len(chunks[name]))), f'C {name}: chunks without a gap')
    rows = [r for k in sorted(chunks[name]) for r in chunks[name][k]]
    need([r[:2] for r in rows] == targets.get(name), f'C {name}: keys and radii')
    hits = [(i, r[2]) for i, r in enumerate(rows) if r[2] != '-1']
    need(hits == ([(495, '120')] if name == 'control' else []), f'C {name}: hits')
    print('C:', name, len(rows), 'targets,', len(hits), 'hits')
print('FAIL' if failed else 'PASS')
sys.exit(bool(failed))
