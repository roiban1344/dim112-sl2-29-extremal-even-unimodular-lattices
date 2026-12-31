#!/usr/bin/env python3
"""The data of the reduction of L112.03-L112.14 to enumerations. No enumeration is run here.

  python3 check_reduction.py          (numpy; about 1 minute, 2.5 GB of memory)

B0    b is symmetric and even and equals ../classification/construction/W_b2/base-gram.txt; the two generators of S
      preserve b; cls(x) = x P0 mod 29 is onto F_29^8 and cls(x g) = cls(x) A_g; the rows of NN lie in the kernel M' of
      cls and det NN = +-29^8, so they are a basis of M'.
input The enumerated forms: in Mprime.in, G = NN b NN^T; in T116.in, G = U b U^T and P = U P0 mod 29, with U unimodular.
table T116.bin (the records code << 8 | norm of mode T, sorted) gives 18,513,600 classes, class 0 is absent, and under
      A_1, A_2 they form 806 orbits, one for each line of representatives.tsv, which gives the minimum on the orbit.
each  X1 b X1^T + X2 b X2^T = 29 G with G = ../classification/lattices/L112.XX/gram.txt; X_i g = K_g X_i;
      X2 P0 = X1 P0 Phi and Phi Psi = 1 mod 29. For each representative c of minimum m and each partner class c Phi, c Psi:
      the partner is not 0 and not in the table, and either 232 - m < 118, or a target (r, t) is assigned to it with
      r >= 232 - m and a word w in the generators with cls(t) = (partner) A_w.
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
D, C = HERE / 'data', HERE.parent / 'classification'
failed = []


def ok(cond, what):
    print('[ok]  ' if cond else '[FAIL]', what, flush=True)
    if not cond:
        failed.append(what)


def mat(rows):
    return np.array(rows, dtype=np.int64)


def read(path):
    return mat([[int(x) for x in l.split()] for l in open(path) if not l.startswith('#')])


def det_mod(m, p):
    a, d = [[int(x) % p for x in r] for r in m], 1
    for i in range(len(a)):
        k = next((r for r in range(i, len(a)) if a[r][i]), None)
        if k is None:
            return 0
        if k != i:
            a[i], a[k], d = a[k], a[i], -d
        d = d * a[i][i] % p
        inv = pow(a[i][i], -1, p)
        for r in range(i + 1, len(a)):
            f = a[r][i] * inv % p
            if f:
                a[r] = [(x - f * y) % p for x, y in zip(a[r], a[i])]
    return d % p


def det(m):
    """Exact determinant by fraction-free elimination (Bareiss)."""
    a, s, prev = [[int(x) for x in r] for r in m], 1, 1
    for i in range(len(a) - 1):
        k = next((r for r in range(i, len(a)) if a[r][i]), None)
        if k is None:
            return 0
        if k != i:
            a[i], a[k], s = a[k], a[i], -s
        for r in range(i + 1, len(a)):
            for c in range(i + 1, len(a)):
                a[r][c] = (a[r][c] * a[i][i] - a[r][i] * a[i][c]) // prev
        prev = a[i][i]
    return s * a[-1][-1]


pw = 29 ** np.arange(8, dtype=np.int64)
digits = lambda c: (c[:, None] // pw[None, :]) % 29
code = lambda d: (d % 29) @ pw
n = 56

# ---- B0 and the enumerated forms
B = {k: mat(v) if k not in ('S', 'A') else [mat(x) for x in v] for k, v in json.load(open(D / 'B0.json')).items()}
b, P0, U = B['b'], B['P0'], B['U']
ok((b == b.T).all() and (np.diag(b) % 2 == 0).all() and (b == read(C / 'construction/W_b2/base-gram.txt')).all(),
   'B0: b is symmetric and even and is the base Gram matrix of the construction')
ok(all((g @ b @ g.T == b).all() and ((g @ P0 - P0 @ A) % 29 == 0).all() for g, A in zip(B['S'], B['A'])),
   'B0: the generators preserve b, and cls(x g) = cls(x) A_g')
tok = [int(x) for x in open(D / 'Mprime.in').read().split()]
GN, NN, b2 = (mat(tok[1 + k * n * n:1 + (k + 1) * n * n]).reshape(n, n) for k in range(3))
rows = next(r for r in ([*range(i, i + 8)] for i in range(n - 7)) if det_mod(P0[r], 29))
ok(((NN @ P0) % 29 == 0).all() and abs(det(NN)) == 29 ** 8 and len(rows) == 8,
   "B0: cls is onto, and the rows of NN are a basis of its kernel M' (index 29^8)")
ok(tok[0] == n and len(tok) == 1 + 3 * n * n and (b2 == b).all() and (GN == NN @ b @ NN.T).all(),
   "input: Mprime.in holds NN b NN^T, NN and b")
tok = [int(x) for x in open(D / 'T116.in').read().split()]
GT, P = mat(tok[1:1 + n * n]).reshape(n, n), mat(tok[1 + n * n:]).reshape(n, 8)
ok(tok[0] == n and (U @ B['U_inverse'] == np.eye(n, dtype=np.int64)).all() and (GT == U @ b @ U.T).all()
   and (P == (U @ P0) % 29).all(), 'input: T116.in holds U b U^T and U P0 mod 29, U unimodular')

# ---- the table of classes with a vector of b <= 116
w = np.fromfile(D / 'T116.bin', dtype='<u8')
c, m = (w >> np.uint64(8)).astype(np.int64), (w & np.uint64(255)).astype(np.int64)
good = bool((c < 29 ** 8).all() and (m >= 2).all() and (m <= 116).all() and (m % 2 == 0).all())
c, m = np.concatenate([c, code(-digits(c))]), np.concatenate([m, m])
o = np.lexsort((m, c))
c, m = c[o], m[o]
first = np.ones(len(c), bool)
first[1:] = c[1:] != c[:-1]
tc, tm = c[first], m[first]
del c, m, o, first
ok(good and len(w) == 9293340 and len(tc) == 18513600 and tc[0] != 0,
   f'table: {len(w)} records, {len(tc)} classes, minimum {tm.min()}, class 0 absent')
reps = [l.rstrip('\n').split('\t') for l in open(D / 'representatives.tsv')][1:]
rm, rv = mat([int(x) for x, _ in reps]), mat([[int(x) for x in v.split()] for _, v in reps])


def find(codes):
    i = np.minimum(np.searchsorted(tc, codes), len(tc) - 1)
    return i, tc[i] == codes


ri, inside = find(code(rv))
owner = np.full(len(tc), -1, dtype=np.int64)
owner[ri] = np.arange(len(ri))
good, front = bool(inside.all()), ri
while len(front):
    nxt = []
    d = digits(tc[front])
    for A in B['A']:
        i, inside = find(code(d @ A))
        good &= bool(inside.all())
        new = owner[i] == -1
        owner[i[new]] = owner[front[new]]
        good &= bool((owner[i] == owner[front]).all())
        nxt.append(i[new])
    front = np.unique(np.concatenate(nxt))
ok(good and len(ri) == 806 and bool((owner >= 0).all()) and bool((tm == rm[owner]).all()),
   'table: closed under A_1, A_2; 806 orbits, one for each representative, with constant minimum')

# ---- the twelve lattices
cases = total = 0
for k in range(3, 15):
    name = f'L112.{k:02d}'
    L = json.load(gzip.open(D / f'lattices/{name}.json.gz', 'rt'))
    X1, X2, Phi, Psi = (mat(L[x]) for x in ('X1', 'X2', 'Phi', 'Psi'))
    G = read(C / f'lattices/{name}/gram.txt')
    ok((X1 @ b @ X1.T + X2 @ b @ X2.T == 29 * G).all()
       and all((X @ g == mat(K) @ X).all() for X in (X1, X2) for g, K in zip(B['S'], L['K']))
       and ((X2 @ P0 - X1 @ P0 % 29 @ Phi) % 29 == 0).all()
       and ((Phi @ Psi) % 29 == np.eye(8, dtype=np.int64)).all(),
       f'{name}: frame of the published Gram matrix, S-equivariant, glued along Phi')
    T = [(int(f[1]), mat([int(x) for x in f[2:]])) for f in (l.split() for l in gzip.open(D / f'targets/{name}.txt.gz', 'rt'))]
    assigned = {(r, s): (t, word) for r, s, t, word in L['assignments']}
    good, need = True, set()
    for s, M in ((1, Phi), (2, Psi)):
        part = (rv @ M) % 29
        good &= bool((part != 0).any(axis=1).all()) and not find(code(part))[1].any()
        for r in range(len(rv)):
            if 232 - rm[r] < 118:
                continue
            need.add((r, s))
            if (r, s) not in assigned:
                good = False
                continue
            t, word = assigned[r, s]
            v = part[r]
            for g in word:
                v = v @ B['A'][g] % 29
            good &= bool(T[t][0] >= 232 - rm[r] and (v == T[t][1] @ P0 % 29).all())
    good &= need == set(assigned) and {t for t, _ in assigned.values()} == set(range(len(T)))
    cases, total = cases + len(need), total + len(T)
    ok(good, f'{name}: {len(need)} partner classes need a closest-vector search; {len(T)} targets cover them')
ok(cases == 12432 and total == 12426, f'{cases} cases, {total} targets')
print('ALL CHECKED' if not failed else f'{len(failed)} FAILED')
sys.exit(bool(failed))
