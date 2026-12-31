#!/usr/bin/env python3
"""Check the logs of the norm-6 searches and of the shells and reflection searches of L112.15.

  python3 check_logs.py            (from this directory)

Checked: the logs are exactly the expected ones; the intervals of representatives in their names cover the ranges of
the paper without gaps or overlaps; each log reaches the end of its interval and ends with its complete exclusion line;
the exit status in status.tsv is 0.  That no vector is missed rests on the interval arithmetic of the driver.
"""
import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
norm = lambda s: re.sub(r'[0-9]+ nodes|elapsed [0-9.]+s?', '', re.sub(r"nodes [0-9]+|'nodes': [0-9]+, ", '', s)).strip()
FIXED = 'Requested fixed projection interval fully excluded.'
EQUAL = 'Requested equal-sign interval fully excluded.'
PLAN = 'Pending strict-side 0, strict-side 1, equal split 0 and 1: [3440, 0, 2210, 2233]'
LISTED = 'All listed source orbits excluded.'
SHELL = 'All parity-six sources were excluded with unrestricted binary and order-29 gluing.'
SIX = 'The signed norm-six shell is complete by the exact theta coefficient.'
PURE = "{'counts': {}, 'vectors': [], 'leaves': 1, 'untabulated': 0}"
SINGLE = {   # job: last line
    'zero-mixed': 'Unbalanced zero projection fully excluded.',
    'norm6-pplus-0': FIXED, 'norm6-pplus-8': FIXED, 'norm6-equal-plan': PLAN,
    'fixed-torus': 'Both short signed-seven torus orbit sets are completely excluded.',
    'shells-0': SIX, 'shells-1': SIX, 'reflection-0': SHELL, 'reflection-1': SHELL,
    'c3-projection': 'First marked rank-32 projection: even unimodular, no norm two; 23915 nodes.',
    'zero-four': 'No norm-four vector can have zero order-three projection.',
    'pure-0': PURE, 'pure-2': PURE,
    **{f'partners-signed-four-{s}': LISTED for s in range(2)},
    **{f'partners-positive-five-{r}': LISTED for r in range(4)},
}
RANGES = {('general', '0'): 7056, ('general', '1'): 18416, ('equal', '0'): 3440, ('equal', '2'): 2210, ('equal', '3'): 2233}
bad = []


def need(condition, *what):
    if not condition:
        bad.append(what)
        print('PROBLEM', *what)


logs = {os.path.basename(p)[:-4]: [norm(l) for l in open(p) if l.strip()]
        for p in sorted(glob.glob(os.path.join(HERE, '*.log')))}
status = {l.split('\t')[0]: l.split('\t')[1].strip() for l in open(os.path.join(HERE, 'status.tsv')) if l.strip()}
intervals = {k: [] for k in RANGES}
for name, a in logs.items():
    if name in SINGLE:
        continue
    m = re.fullmatch(r'norm6-(general|equal)-([0-3])-(\d+)-(\d+)', name)
    need(m, name, 'unexpected log')
    if not m:
        continue
    kind, part, lo, hi = m.groups()
    intervals[kind, part].append((int(lo), int(hi)))
    need(a[-1] == (FIXED if kind == 'general' else EQUAL), name, 'last line', a[-1])
    need(re.match(rf'{int(hi)}/{int(hi)} (no match|complete);', a[-2]), name, 'end of the interval not reached', a[-2])
for key, end in RANGES.items():
    at = 0
    for lo, hi in sorted(intervals[key]):
        need(lo == at and hi > lo, key, 'gap or overlap at', at, lo)
        at = hi
    need(at == end, key, 'covered up to', at, 'instead of', end)
for name, last in SINGLE.items():
    need(name in logs and logs[name][-1] == norm(last), name, 'log missing or incomplete')
need(set(status) == set(logs) and set(status.values()) == {'0'}, 'status.tsv: missing jobs or nonzero exit status')
print(len(logs), 'logs;', {f'{k[0]}-{k[1]}': f'{len(v)} intervals, [0,{RANGES[k]})' for k, v in intervals.items()})
print('FAIL' if bad else 'PASS')
sys.exit(1 if bad else 0)
