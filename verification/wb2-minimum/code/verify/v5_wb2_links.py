#!/usr/bin/env python3
"""How the recorded runs for L112.03-14 connect to the data of the reduction lemma. No enumeration is run.

Needs numpy, the release assets in certificates/Wb2/assets (code/verify/fetch.sh) and about 2.5 GB of memory.
About 2 minutes. `--part tables`, `--part inputs` or `--part bounds` runs one part; the record then says
"incomplete".

tables (hT1, hT2, hT3; about 70 seconds)
 K1  The class table, rebuilt from the four T116 .bin files (code = class digits of y Pr mod 29 in base 29, and the
     norm): every record has code < 29^8 and an even norm in [2, 116]; with the negated classes added and the
     minimum taken per class, 9,293,340 records give 18,513,600 classes; class 0 is absent.
 K2  The 806 representatives of tables/reps.json, under the class matrices A_1, A_2 of inputs/b0.json (row vector
     c -> c A_g mod 29): the table is closed under A_g, every class is reached from exactly one representative, the
     minimum is constant on each orbit, each representative is the smallest code of its orbit and its stored minimum
     is the table minimum.
 K2W The words of hT1: a tree on the whole table, built under the inverse matrices, with edges d -> d A_g, each edge
     checked with A_g itself, and rooted at the representatives. Following it from a class spells a word w with
     clsW w c = repC k.
 K3  For each lattice file assets/lattices/L112.XX.lat.json, the partner class c Phi (side 1) or c Psi (side 2) of
     every representative c: state 0 -> in the table with the stored value and m1 + m2 > 232; state 1 -> not in the
     table, nonzero and 232 - m1 < 118; state 2 -> not in the table, nonzero, a target of radius >= 232 - m1 whose
     stored word maps the partner class to the class of the target.

inputs (the files the binary read are the data of the Lean statements; under a second)
 L1  inputs/T116.in: n = 56; G = B0.GTL = NumData.GTL and P (56 x 8, entries 0..28) = B0.PrL, in the Lean sources.
 L2  inputs/Mprime.in: G = B0.GNL = NumData.GNL, N = B0.NNL, b = B0.bL, and G = N b N^T in integers. The C runs read
     byte-identical copies of this file (their sha256 is in recorded/RECORD.json).
 L3  inputs/gso-*.txt: 1 + 56 + 56*55/2 tokens, each a normalised hexadecimal double, so that reading with %la is
     exact; the exact values equal Python's float.fromhex; the text equals the string embedded in the Lean data; r > 0.
 L4  The recorded binary assets/enum/enum (sha256 dc9354d3...) in mode D prints, from the same Gram matrices, GSO
     files equal to inputs/gso-*.txt byte for byte. This needs an x86-64 Linux machine; elsewhere it is not run.
 L5  Every target file has lines of 2 + 56 + 56 tokens (key of at most 127 characters, integer radius, decimals
     without exponent, integers); every recorded output has as many lines as targets, 5 fields, the same key and
     radius on each line, hit = -1, lines shorter than 255 characters. The control of class 0 stops at its hit.
 L6  The job logs: every T, N and C job read the intended GSO file; T: prefix totals, no float-only solutions,
     checkpoint = progress = final log line; N232: hit=-1.
 L7  The targets that the Lean checks see are the targets of the runs: for each lattice the multiset of (radius,
     integer target, decimal strings) of assets/runs/cvp/L112.XX.tg equals the targets of L112.XX.lat.json with the
     strings of L112.XX.tau.json, from which lean/tools/gen_data.py writes the Lean data; 12,426 in all. num/num.json
     has the GSO strings of inputs/ and the matrices GT, GN of the Lean data.
 L8  The Gram matrix of each L112.XX.lat.json, about which the Lean theorem L112_XX_extremal speaks, is
     lattices/L112.XX/gram.txt.

bounds (exact rational arithmetic; about a second)
 Lemma V of section A.3 of the appendix: for T116, N232, the 12,426 targets and the control, a box containing every
 node the enumerator visits, and the resulting bounds on all integer intermediates of the recorded source.
"""
import argparse
import ast
import json
import platform
import re
import subprocess
import sys
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from lib.data import read_matrix  # noqa: E402
from lib.report import REPO, CheckFailed, Report, require  # noqa: E402

WB2 = REPO / 'certificates' / 'Wb2'
INP = WB2 / 'inputs'
REC = WB2 / 'recorded'
ASSETS = WB2 / 'assets'
LEAN = REPO / 'lean'
LATTICES = [f'L112.{k:02d}' for k in range(3, 15)]
B0D = LEAN / 'EEUL' / 'SL29' / 'B0Data.lean'
NUMD = LEAN / 'EEULFastData' / 'SL29NumData.lean'
n = 56


def inputs_of(parts):
    files = []
    if 'tables' in parts:
        files += [ASSETS / 'runs' / 'T116' / f'T116-{j}of4.bin' for j in range(4)]
        files += [INP / 'b0.json', WB2 / 'tables' / 'reps.json']
        files += [ASSETS / 'lattices' / f'{x}.lat.json' for x in LATTICES]
    if 'inputs' in parts:
        files += [INP / f for f in ('T116.in', 'Mprime.in', 'gso-T116.txt', 'gso-cvp.txt')] + [B0D, NUMD]
        files += [ASSETS / 'enum' / 'enum']
        files += [ASSETS / 'runs' / 'cvp' / f'{x}.tg' for x in LATTICES + ['control-class0']]
        files += [REC / 'cvp' / f'{x}.out' for x in LATTICES + ['control-class0']]
        files += [ASSETS / 'lattices' / f'{x}.{s}.json' for x in LATTICES for s in ('lat', 'tau')]
        files += [WB2 / 'num' / 'num.json'] + [REPO / 'lattices' / x / 'gram.txt' for x in LATTICES]
    if 'bounds' in parts:
        files += [INP / f for f in ('T116.in', 'Mprime.in', 'gso-T116.txt', 'gso-cvp.txt')]
        files += [ASSETS / 'runs' / 'cvp' / f'{x}.tg' for x in LATTICES + ['control-class0']]
    return list(dict.fromkeys(files))


def read_in(path, shapes):
    tok = path.read_text().split()
    count, pos, out = int(tok[0]), 1, []
    for rows, cols in shapes:
        require(pos + rows * cols <= len(tok), f'{path.name}: too short')
        out.append([[int(tok[pos + i * cols + j]) for j in range(cols)] for i in range(rows)])
        pos += rows * cols
    return count, out, len(tok) - pos


# ---------------------------------------------------------------- tables
def part_tables(report):
    import numpy as np

    pw = 29 ** np.arange(8, dtype=np.int64)

    def digits(c):
        return (c[:, None] // pw[None, :]) % 29

    def enc(d):
        return (d % 29) @ pw

    cs, ms = [], []
    for j in range(4):
        w = np.fromfile(ASSETS / 'runs' / 'T116' / f'T116-{j}of4.bin', dtype='<u8')
        cs.append((w >> np.uint64(8)).astype(np.int64))
        ms.append((w & np.uint64(255)).astype(np.int64))
    c, m = np.concatenate(cs), np.concatenate(ms)
    records_ok = bool((c < 29 ** 8).all() and (m >= 2).all() and (m <= 116).all() and (m % 2 == 0).all())
    allc, allm = np.concatenate([c, enc(-digits(c))]), np.concatenate([m, m])
    order = np.lexsort((allm, allc))
    allc, allm = allc[order], allm[order]
    first = np.ones(len(allc), bool)
    first[1:] = allc[1:] != allc[:-1]
    tc, tm = allc[first], allm[first]
    del allc, allm, order, first
    N = len(tc)
    report.check(records_ok and len(c) == 9293340 and N == 18513600 and tc[0] != 0,
                 f'K1: {len(c)} records of the four T116 parts give {N} classes, minimum {int(tm.min())}, class 0 '
                 f'absent')

    b0 = json.loads((INP / 'b0.json').read_text())
    A = [np.array(a, dtype=np.int64) for a in b0['A']]
    P0 = np.array(b0['P0'], dtype=np.int64)
    reps = json.loads((WB2 / 'tables' / 'reps.json').read_text())
    rc = np.array([int(enc(np.array(d))) for _, d in reps], dtype=np.int64)
    rm = np.array([mm for mm, _ in reps], dtype=np.int64)
    owner = np.full(N, -1, dtype=np.int64)
    ri = np.searchsorted(tc, rc)
    good = bool((ri < N).all() and (tc[np.minimum(ri, N - 1)] == rc).all())
    closed = True
    owner[ri] = np.arange(len(rc))
    front, steps = ri, 0
    while len(front):
        nxt = []
        dg = digits(tc[front])
        for Ag in A:
            im = enc(dg @ Ag)
            ii = np.searchsorted(tc, im)
            inside = (ii < N) & (tc[np.minimum(ii, N - 1)] == im)
            closed &= bool(inside.all())
            ii, src = ii[inside], front[inside]
            new = owner[ii] == -1
            owner[ii[new]] = owner[src[new]]
            good &= not (owner[ii] != owner[src]).any()
            nxt.append(np.unique(ii[new]))
        front = np.unique(np.concatenate(nxt))
        steps += 1
    reached = bool((owner >= 0).all())
    orbits = len(np.unique(owner)) == len(rc) == 806
    min_const = bool((tm == rm[owner]).all())
    smallest = np.full(len(rc), np.iinfo(np.int64).max)
    np.minimum.at(smallest, owner, tc)
    rep_small = bool((smallest == rc).all())
    report.check(good and closed and reached and orbits and min_const and rep_small,
                 f'K2: {len(rc)} representatives; the table is closed under A_1, A_2 and splits into {len(rc)} orbits '
                 f'(depth {steps}); the minimum is constant on each orbit and each representative is the smallest '
                 f'code of its orbit')

    def inv_mod(mx, q=29):
        a = [[int(x) % q for x in row] + [int(i == j) for j in range(8)] for i, row in enumerate(mx)]
        for col in range(8):
            piv = next(r for r in range(col, 8) if a[r][col])
            a[col], a[piv] = a[piv], a[col]
            iv = pow(a[col][col], -1, q)
            a[col] = [x * iv % q for x in a[col]]
            for r in range(8):
                if r != col and a[r][col]:
                    f = a[r][col]
                    a[r] = [(x - f * y) % q for x, y in zip(a[r], a[col])]
        return np.array([row[8:] for row in a], dtype=np.int64)

    Ainv = [inv_mod(Ag) for Ag in A]
    inv_ok = all(bool(((Ag @ Ai) % 29 == np.eye(8, dtype=np.int64)).all()) for Ag, Ai in zip(A, Ainv))
    parent = np.full(N, -1, dtype=np.int64)
    gen = np.full(N, -1, dtype=np.int8)
    depth = np.full(N, -1, dtype=np.int32)
    parent[ri], depth[ri] = ri, 0
    front, level = ri, 0
    while len(front):
        nxt = []
        dg = digits(tc[front])
        for g, Ai in enumerate(Ainv):
            pre = enc(dg @ Ai)
            ii = np.searchsorted(tc, pre)
            inside = (ii < N) & (tc[np.minimum(ii, N - 1)] == pre)
            ii, src = ii[inside], front[inside]
            new = depth[ii] == -1
            ii, src = ii[new], src[new]
            ii, at = np.unique(ii, return_index=True)
            parent[ii], gen[ii], depth[ii] = src[at], g, level + 1
            nxt.append(ii)
        front = np.unique(np.concatenate(nxt))
        level += 1
    nonroot = depth > 0
    edge_ok = bool((depth >= 0).all())
    for g, Ag in enumerate(A):
        sel = np.nonzero(nonroot & (gen == g))[0]
        for start in range(0, len(sel), 1 << 22):
            blk = sel[start:start + (1 << 22)]
            edge_ok &= bool((enc(digits(tc[blk]) @ Ag) == tc[parent[blk]]).all())
    edge_ok &= bool((depth[parent[nonroot]] == depth[nonroot] - 1).all() and (parent[ri] == ri).all())
    root = parent.copy()
    for _ in range(int(depth.max())):
        root = parent[root]
    root_ok = bool((root == ri[owner]).all())
    report.check(inv_ok and edge_ok and root_ok,
                 f'K2W: a tree on all {N} classes with checked edges d -> d A_g, of depth {int(depth.max())}, leads '
                 f'from every class to the representative of its orbit (the words of hT1)')
    del parent, gen, depth, root, owner

    def in_table(code):
        i = int(np.searchsorted(tc, code))
        return int(tm[i]) if i < N and tc[i] == code else None

    total = {0: 0, 1: 0, 2: 0}
    for ident in LATTICES:
        lat = json.loads((ASSETS / 'lattices' / f'{ident}.lat.json').read_text())
        Phi, Psi = np.array(lat['Phi'], dtype=np.int64), np.array(lat['Psi'], dtype=np.int64)
        targets, partners = lat['targets'], lat['partners']
        good = len(partners) == 2 * len(rc)
        count = {0: 0, 1: 0, 2: 0}
        for k in range(len(rc)):
            v = digits(rc[k:k + 1])[0]
            for s, M in ((1, Phi), (2, Psi)):
                side, state, value, ti, word = partners[2 * k + s - 1]
                ct = (v @ M) % 29
                code, m1 = int(enc(ct)), int(rm[k])
                hit = in_table(code)
                count[state] += 1
                good &= side == s and code != 0
                if state == 0:
                    good &= hit == value and m1 + value > 232
                elif state == 1:
                    good &= hit is None and 232 - m1 < 118
                else:
                    good &= hit is None and value == code and targets[ti][0] >= 232 - m1
                    cur = ct.copy()
                    for g in word:
                        cur = (cur @ A[g]) % 29
                    good &= bool((cur == (np.array(targets[ti][1], dtype=np.int64) @ P0) % 29).all())
        for state in total:
            total[state] += count[state]
        report.check(good, f'K3: {ident} (class {lat["cls"]}): partner states {count}, {len(targets)} targets')
    report.check(total == {0: 0, 1: 6912, 2: 12432}, f'K3: partner states over the 12 lattices {total}')


# ---------------------------------------------------------------- inputs
def lean_ints(path, name):
    text = path.read_text()
    found = re.search(r'def ' + name + r' : List \(List Int\) := (.*?)(?=\n\n|\n/--|\ndef |\nend )', text, re.S)
    require(found, f'{path.name}: no definition {name}')
    s = re.sub(r'\(\.negSucc (\d+)\)', lambda mt: str(-int(mt[1]) - 1), found.group(1))
    return ast.literal_eval(re.sub(r'\(\.ofNat (\d+)\)', r'\1', s).strip())


HEX = re.compile(r'^(-?)0x([01])(?:\.([0-9a-f]{1,13}))?p([+-]\d+)$')


def hex_exact(s):
    mt = HEX.match(s)
    require(mt, f'not a hexadecimal double: {s}')
    sign, lead, frac, e = mt[1], int(mt[2]), mt[3] or '', int(mt[4])
    v = Q(lead * 16 ** len(frac) + (int(frac, 16) if frac else 0), 16 ** len(frac)) * Q(2) ** e
    normal = (lead == 1 and -1022 <= e <= 1023) or (lead == 0 and frac == '' and e == 0)
    return (-v if sign else v), normal


def part_inputs(report):
    bL, NNL, GNL, GTL, PrL = (lean_ints(B0D, k) for k in ('bL', 'NNL', 'GNL', 'GTL', 'PrL'))
    nGT, nGN = lean_ints(NUMD, 'GTL'), lean_ints(NUMD, 'GNL')

    count, (G, P), extra = read_in(INP / 'T116.in', [(n, n), (n, 8)])
    report.check(count == n and extra == 0 and G == GTL == nGT and P == PrL and all(0 <= x <= 28 for r in P for x in r),
                 'L1: T116.in is the Gram matrix and class map of the Lean data (B0.GTL, NumData.GTL, B0.PrL)')

    count, (G2, N2, b2), extra = read_in(INP / 'Mprime.in', [(n, n)] * 3)
    GN = [[sum(N2[i][k] * b2[k][l] * N2[j][l] for k in range(n) for l in range(n)) for j in range(n)] for i in range(n)]
    report.check(count == n and extra == 0 and G2 == GNL == nGN and N2 == NNL and b2 == bL and GN == G2,
                 'L2: Mprime.in is G = N b N^T with G, N, b of the Lean data (B0.GNL, B0.NNL, B0.bL, NumData.GNL)')

    numd = NUMD.read_text()
    for name, var in (('gso-T116.txt', 'gsoTS'), ('gso-cvp.txt', 'gsoNS')):
        text = (INP / name).read_text()
        tok = text.split()
        good = int(tok[0]) == n and len(tok) == 1 + n + n * (n - 1) // 2
        vals = [hex_exact(t) for t in tok[1:]]
        good &= all(normal for _, normal in vals)
        good &= all(v == Q(float.fromhex(t)) for (v, _), t in zip(vals, tok[1:]))
        good &= all(v > 0 for v, _ in vals[:n])
        embedded = re.search(r'def ' + var + r' : String := (".*")', numd)
        good &= bool(embedded) and json.loads(embedded.group(1)) == text
        report.check(good, f'L3: {name} has exact normalised doubles, r > 0, and is the string {var} of the Lean data')

    enum = ASSETS / 'enum' / 'enum'
    if platform.system() == 'Linux' and platform.machine() in ('x86_64', 'AMD64'):
        enum.chmod(enum.stat().st_mode | 0o100)
        complete = True
        for inp, name in ((INP / 'T116.in', 'gso-T116.txt'), (INP / 'Mprime.in', 'gso-cvp.txt')):
            run = subprocess.run([str(enum), 'D', str(inp)], capture_output=True, text=True,
                                 env={'PATH': '/usr/bin:/bin'})
            if run.returncode == -4:   # SIGILL: built with -march=native for the CPU of the recorded runs
                print('[not run] L4: this CPU lacks an instruction of the recorded binary')
                complete = False
                continue
            report.check(run.returncode == 0 and run.stdout == (INP / name).read_text(),
                         f'L4: the recorded binary in mode D on {inp.name} prints {name}')
    else:
        print('[not run] L4 needs an x86-64 Linux machine')
        complete = False

    dec = re.compile(r'^-?\d+(\.\d+)?$')
    total = 0
    for ident in LATTICES + ['control-class0']:
        tl = (ASSETS / 'runs' / 'cvp' / f'{ident}.tg').read_text().splitlines()
        ol = (REC / 'cvp' / f'{ident}.out').read_text().splitlines()
        control = ident == 'control-class0'
        good = (len(ol) <= len(tl) and int(ol[-1].split()[2]) >= 0) if control else len(tl) == len(ol)
        for i, (a, b) in enumerate(zip(tl, ol)):
            ta, tb = a.split(), b.split()
            good &= len(ta) == 2 + 2 * n and len(ta[0]) <= 127 and ta[1].lstrip('-').isdigit()
            good &= all(dec.match(x) for x in ta[2:2 + n]) and all(x.lstrip('-').isdigit() for x in ta[2 + n:])
            good &= (len(tb) == 5 and tb[:2] == ta[:2] and len(b) < 255
                     and (tb[2] == '-1' or (control and i == len(ol) - 1)))
        if not control:
            total += len(tl)
        report.check(good, f'L5: {ident}: {len(tl)} targets, {len(ol)} output lines'
                     + (f', stops at the hit of norm {ol[-1].split()[2]}' if control else ', no hit'))
    report.check(total == 12426, f'L5: {total} targets over the 12 lattices')

    for j in range(4):
        log = (REC / 'T116' / f'T116-{j}-job.log').read_text()
        pre = re.search(r'接頭辞 (\d+)（数えるのに (\d+) 節点）再開 (\d+)', log)
        done = re.search(r'done: 解 (\d+)（浮動小数点だけ通ったもの (\d+)）節点 (\d+)', log)
        ck = (REC / 'T116' / f'T116-{j}of4.ckpt').read_text().split()
        pr = json.loads((REC / 'T116' / f'T116-progress-{j}of4.json').read_text())
        good = bool('GSO をファイルから読んだ: runs/2026-10-22-sl29-cert/gso-T116.txt' in log and pre and done
                    and pre[1] == '654262' and pre[2] == '1169731' and pre[3] == '0' and done[2] == '0'
                    and int(ck[0]) == int(ck[5]) == pr['total_prefixes'] == pr['done_prefix_index'] == 654262
                    and int(ck[2]) == int(done[1]) == pr['solutions'] and pr['state'] == 'finished')
        report.check(good, f'L6: T116 part {j}: read gso-T116.txt, no restart, {done[1] if done else "?"} solutions, '
                     f'checkpoint = progress = log')
    log = (REC / 'N232' / 'N232.log').read_text()
    report.check('gso-cvp.txt' in log and 'N: R=232 hit=-1 ' in log, 'L6: N232 read gso-cvp.txt and printed hit=-1')
    for g in 'ABC':
        log = (REC / 'cvp' / f'decide-c{g}-job.log').read_text()
        k = log.count('GSO をファイルから読んだ:')
        report.check(k >= 4 and 'gso-cvp.txt' in log, f'L6: decide-c{g}: {k} C runs read gso-cvp.txt')

    num = json.loads((WB2 / 'num' / 'num.json').read_text())
    report.check(num['gsoT'] == (INP / 'gso-T116.txt').read_text() and num['gsoN'] == (INP / 'gso-cvp.txt').read_text()
                 and num['GT'] == GTL and num['GN'] == GNL,
                 'L7: num/num.json has the GSO strings of inputs/ and the matrices GT, GN of the Lean data')
    total = 0
    for ident in LATTICES:
        lat = json.loads((ASSETS / 'lattices' / f'{ident}.lat.json').read_text())
        taus = json.loads((ASSETS / 'lattices' / f'{ident}.tau.json').read_text())
        rows = [line.split() for line in (ASSETS / 'runs' / 'cvp' / f'{ident}.tg').read_text().splitlines()]
        run = sorted((int(x[1]), tuple(map(int, x[2 + n:])), tuple(x[2:2 + n])) for x in rows)
        lean = sorted((a[0], tuple(a[1]), tuple(t.split())) for a, t in zip(lat['targets'], taus))
        report.check(len(taus) == len(lat['targets']) == len(rows) and run == lean,
                     f'L7: {ident}: the {len(rows)} targets of the run are the targets and strings of the Lean data')
        total += len(rows)
        gram = read_matrix(REPO / 'lattices' / ident / 'gram.txt', 112, 112)
        report.check(lat['Gram'] == gram, f'L8: the Gram matrix of {ident}.lat.json is lattices/{ident}/gram.txt')
    report.check(total == 12426, f'L7: {total} targets in all')
    return complete


# ---------------------------------------------------------------- bounds
u, uL = Q(1, 2 ** 53), Q(1, 2 ** 64)
eta, etaL = Q(1, 2 ** 1075), Q(1, 2 ** 16446)
I64, I128 = 2 ** 63 - 1, 2 ** 127 - 1


def sqrt_up(x, bits=80):
    s = 2 ** bits
    return Q(isqrt(-((-x.numerator * s * s) // x.denominator)) + 1, s)


def read_gso(path):
    t = path.read_text().split()
    v = [Q(float.fromhex(x)) for x in t[1:]]
    r, mu, pos = v[:n], [[Q(0)] * n for _ in range(n)], n
    for i in range(n):
        for j in range(i):
            mu[i][j] = v[pos]
            pos += 1
    return r, mu


def d_vector(r, mu):
    Minv = [[Q(0)] * n for _ in range(n)]
    for l in range(n):
        Minv[l][l] = Q(1)
        for i in range(l + 1, n):
            Minv[i][l] = -sum((mu[i][m] * Minv[m][l] for m in range(l, i)), Q(0))
    return [sum((Minv[i][l] ** 2 / r[i] for i in range(l, n)), Q(0)) for l in range(n)]


def box(r, mu, D, R, T):
    """Lemma V for one instance. T[j] >= |tau~_j| (0 for T and N). Returns (ok, Yv, Yc)."""
    B, Bp = Q(R) + Q(1, 2), Q(R) + 1
    has_t = any(T)
    W = [T[k] + sum((T[l] * abs(mu[l][k]) for l in range(k + 1, n)), Q(0)) for k in range(n)]
    Yp = [sqrt_up(Bp * D[l]) + T[l] for l in range(n)]
    e = []
    for k in range(n):
        m = n - 1 - k
        pL, p = (1 + uL) ** (2 * m), (1 + u) ** (2 * m)
        ew = ((1 + u) * (pL * 3 * m * etaL + (pL - 1) * W[k]) + u * W[k] + eta) if has_t else Q(0)
        e.append(p * (ew + 3 * m * eta) + (p - 1) * (W[k] + sum((abs(mu[j][k]) * Yp[j] for j in range(k + 1, n)), Q(0))))
    sr = sum(r, Q(0))
    rp1 = ((B + n * eta) / (1 - u) ** n + n * eta) / (1 - u)
    rd2 = (rp1 + eta * sr) / (1 - u)
    sa = (sqrt_up(rd2) + eta * sqrt_up(sr)) / (1 - u)
    se = sqrt_up(sum((r[k] * (e[k] + eta) ** 2 for k in range(n)), Q(0)))
    ok = (sa + se) ** 2 <= Bp
    Yv = [int(y) for y in Yp]
    Yc = [int(W[k] + e[k] + sum((abs(mu[j][k]) * Yv[j] for j in range(k + 1, n)), Q(0)) + sqrt_up(Bp / r[k]) + 1)
          for k in range(n)]
    return ok, Yv, Yc


def part_bounds(report):
    rT, muT = read_gso(INP / 'gso-T116.txt')
    _, (GT, Pr), _ = read_in(INP / 'T116.in', [(n, n), (n, 8)])
    ok, Yv, Yc = box(rT, muT, d_vector(rT, muT), 116, [Q(0)] * n)
    row = [sum(abs(GT[i][j]) * Yv[j] for j in range(n)) for i in range(n)]
    s_max = sum(Yv[i] * row[i] for i in range(n))
    a_max = max(sum(abs(Pr[i][c]) * Yv[i] for i in range(n)) for c in range(8))
    report.check(ok and s_max < I128 and a_max < I64 and max(Yc) < 2 ** 53 and ((29 ** 8 - 1) << 8 | 255) < 2 ** 64,
                 f'bounds T116: every visited node has |y_l| <= {max(Yv)}; leaf sums <= 2^{s_max.bit_length()} '
                 f'(< 2^127), class digit sums <= {a_max} (< 2^63), codes < 2^64, |y| < 2^53')

    rN, muN = read_gso(INP / 'gso-cvp.txt')
    _, (GN, NN, bB), _ = read_in(INP / 'Mprime.in', [(n, n)] * 3)
    DN = d_vector(rN, muN)
    ok, Yv, Yc = box(rN, muN, DN, 232, [Q(0)] * n)
    row = [sum(abs(GN[i][j]) * Yv[j] for j in range(n)) for i in range(n)]
    s_max = sum(Yv[i] * row[i] for i in range(n))
    report.check(ok and s_max < I128 and max(Yc) < 2 ** 53,
                 f'bounds N232: every visited node has |y_l| <= {max(Yv)}; leaf sums <= 2^{s_max.bit_length()} '
                 f'(< 2^127), |y| < 2^53')

    groups = {'the 12 lattices': [ASSETS / 'runs' / 'cvp' / f'{x}.tg' for x in LATTICES],
              'the control of class 0': [ASSETS / 'runs' / 'cvp' / 'control-class0.tg']}
    for name, files in groups.items():
        Ts, tmax, Rmax, count = [Q(0)] * n, [0] * n, 0, 0
        for f in files:
            for line in f.read_text().splitlines():
                x = line.split()
                count += 1
                Rmax = max(Rmax, int(x[1]))
                for j in range(n):
                    Ts[j] = max(Ts[j], abs(Q(x[2 + j])))
                    tmax[j] = max(tmax[j], abs(int(x[2 + n + j])))
        T = [s * (1 + u) + eta for s in Ts]
        ok, Yv, Yc = box(rN, muN, DN, Rmax, T)
        X = [tmax[j] + sum(Yv[i] * abs(NN[i][j]) for i in range(n)) for j in range(n)]
        row = [sum(abs(bB[i][j]) * X[j] for j in range(n)) for i in range(n)]
        s_max = sum(X[i] * row[i] for i in range(n))
        report.check(ok and max(X) < I64 and s_max < I128 and max(Yc) < 2 ** 53,
                     f'bounds C, {name} ({count} targets, radius <= {Rmax}): |x_j| <= {max(X)} (< 2^63), leaf sums '
                     f'<= 2^{s_max.bit_length()} (< 2^127), |y| < 2^53')


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--part', choices=('tables', 'inputs', 'bounds'), action='append')
    parser.add_argument('--out-dir')
    args = parser.parse_args()
    parts = args.part or ['tables', 'inputs', 'bounds']
    report = Report('v5_wb2_links', [__file__], inputs_of(parts), args.out_dir)
    try:
        missing = [p for p in inputs_of(parts) if not p.exists()]
        require(not missing, 'missing: ' + ', '.join(str(p.relative_to(REPO)) for p in missing[:3])
                + (' (run code/verify/fetch.sh for the release assets)' if any('assets' in p.parts for p in missing) else ''))
        complete = len(parts) == 3
        if 'inputs' in parts:
            complete &= part_inputs(report)
        if 'bounds' in parts:
            part_bounds(report)
        if 'tables' in parts:
            try:
                import numpy  # noqa: F401
            except ImportError:
                raise CheckFailed('the part tables needs numpy')
            part_tables(report)
    except CheckFailed as error:
        return report.fail(error)
    status = report.finish(complete)
    print('\nALL PASSED' if status == 0 and complete else '\nINCOMPLETE' if status == 0 else '\nFAILED',
          '(the outputs of exhaustive runs are records, not certificates; see certificates/Wb2/README.md)')
    return status if complete or status else 2


if __name__ == '__main__':
    sys.exit(main())
