#!/usr/bin/env python3
"""Verify that L112b has minimum norm 10, from gram.txt, generators.txt and the files of this directory.
L112b の最小ノルムが 10 であることを、gram.txt・generators.txt とこのディレクトリのファイルから確かめる。

Requirements / 必要なもの: Python 3.11+, numpy, a C compiler (cc; OpenMP optional).
The large files assets/norm8-orbits-A.npz and assets/certificates-88.npz are release assets (see README).
大きいファイル assets/*.npz はリリースの添付物（README 参照）。

Steps (each prints [ok] or [FAIL]; the run ends with PASSED or FAILED):
手順（各段が [ok] か [FAIL] を出し、最後に PASSED か FAILED）:
  1 frame   X = {(x YA + v YB)/2 : v ≡ x phi (mod 2)} with A, B even unimodular of dimension 56, phi equivariant
            and parity preserving; the order-3 automorphism cX is compatible.                       (seconds)
  2 min     no nonzero vector of norm <= 4 in A and in B (interval-arithmetic enumeration).   (~20 min each)
  3 min6    the 656 + 656 orbit representatives generate all minimal vectors (count = theta coefficient).
  4 (6,6)   the classes of A(6) mapped by phi and the classes of B(6) are disjoint.
  5 odd     coset certificates: every coset r phi (r in A(6)) and s phi^-1 (s in B(6)) has minimum >= 14.
  6 table8  the table of norm-8 orbit representatives of A is complete (sum of orbit sizes = theta coefficient).
  7 (8,8)   every coset x phi (x in A(8)) has minimum >= 12, through the certificates (the longest step).
  + controls: wrong certificates for cosets that contain short vectors must be rejected.
Conclusion: by the midpoint lemma (README §2) no vector of norm <= 8 exists in X, so min X = 10.

Run / 実行:   python3 verify.py [--skip-min] [--sample N] [--threads T]
  --skip-min   skip step 2 / 段 2 を飛ばす
  --sample N   in step 7 check only N random certificates (not a proof; for a quick look)
               段 7 で無作為の N 個だけ検査（証明ではない。手早い確認用）
"""
import argparse
import ctypes
import hashlib
import math
import os
import subprocess
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ENTRY = HERE.parent
FAILED = []
T0 = time.time()


def say(msg):
    print(f"[{time.time() - T0:8.1f} s] {msg}", flush=True)


def ok(cond, msg):
    say(("[ok]   " if cond else "[FAIL] ") + msg)
    if not cond:
        FAILED.append(msg)
    return cond


# ---------------------------------------------------------------- files
def read_blocks(path):
    """Integer matrices separated by '# name' lines -> {name: list of rows}. Unnamed leading block: '_'."""
    out, name, cur = {}, "_", []
    for line in open(path):
        s = line.strip()
        if not s:
            continue
        if s.startswith("#"):
            if cur:
                out[name] = cur
                cur = []
            name = s[1:].strip()
            continue
        cur.append([int(t) for t in s.split()])
    if cur:
        out[name] = cur
    return out


def read_matrices(path):
    """Matrices of a file in which every matrix follows a comment line (gram.txt, generators.txt)."""
    mats, cur = [], []
    for line in open(path):
        s = line.strip()
        if not s or s.startswith("#"):
            if cur:
                mats.append(cur)
                cur = []
            continue
        cur.append([int(t) for t in s.split()])
    if cur:
        mats.append(cur)
    return mats


def O(rows):
    """numpy array of Python ints (exact)."""
    return np.array(rows, dtype=object)


def det_bareiss(M):
    A = [list(map(int, r)) for r in M]
    n, sign, prev = len(A), 1, 1
    for k in range(n - 1):
        if A[k][k] == 0:
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    A[k], A[i] = A[i], A[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def inverse_unimodular(M):
    """Exact inverse of an integer matrix with det +-1 (Gauss-Jordan over the rationals)."""
    n = len(M)
    A = [[Fraction(int(x)) for x in r] + [Fraction(int(i == j)) for j in range(n)] for i, r in enumerate(M)]
    for c in range(n):
        p = next(i for i in range(c, n) if A[i][c] != 0)
        A[c], A[p] = A[p], A[c]
        pv = A[c][c]
        A[c] = [x / pv for x in A[c]]
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[c])]
    inv = [r[n:] for r in A]
    assert all(x.denominator == 1 for r in inv for x in r)
    return O([[int(x) for x in r] for r in inv])


# ---------------------------------------------------------------- theta series of an extremal lattice of dimension 56
def extremal_theta_56(nmax=5):
    """Coefficients of the theta series (in q = e^{2 pi i z}, norm 2k at q^k) of a 56-dimensional even unimodular
    lattice with minimum 6: the modular form of weight 28 with constant term 1 and vanishing q, q^2 coefficients
    (basis E4^7, E4^4 Delta, E4 Delta^2 of the 3-dimensional space). 56 次元・最小 6 の偶ユニモジュラー格子のテータ級数。"""
    N = nmax + 1
    def mul(a, b):
        return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(N)]
    E4 = [1] + [240 * sum(d ** 3 for d in range(1, n + 1) if n % d == 0) for n in range(1, N)]
    P = [1] + [0] * (N - 1)
    for n in range(1, N):
        for _ in range(24):
            P = [P[k] - (P[k - n] if k >= n else 0) for k in range(N)]
    D = [0] + P[:N - 1]                          # Delta = q prod (1 - q^n)^24
    def pw(a, e):
        r = [1] + [0] * (N - 1)
        for _ in range(e):
            r = mul(r, a)
        return r
    b0, b1, b2 = pw(E4, 7), mul(pw(E4, 4), D), mul(E4, mul(D, D))
    # b0 + s b1 + t b2 has zero q^1 and q^2 coefficients
    a11, a12, r1 = Fraction(b1[1]), Fraction(b2[1]), Fraction(-b0[1])
    a21, a22, r2 = Fraction(b1[2]), Fraction(b2[2]), Fraction(-b0[2])
    det = a11 * a22 - a12 * a21
    s = (r1 * a22 - a12 * r2) / det
    t = (a11 * r2 - a21 * r1) / det
    th = [b0[k] + s * b1[k] + t * b2[k] for k in range(N)]
    assert all(x.denominator == 1 for x in th) and th[0] == 1 and th[1] == th[2] == 0
    return [int(x) for x in th]


# ---------------------------------------------------------------- F_2 helpers (row vectors, bit i = coordinate i)
BITS = np.uint64(1) << np.arange(56, dtype=np.uint64)


def keys_of(V):
    out = np.empty(len(V), dtype=np.uint64)
    for i in range(0, len(V), 1 << 18):
        b = (np.asarray(V[i:i + (1 << 18)]).astype(np.int64) & 1).astype(np.uint64)
        out[i:i + (1 << 18)] = (b * BITS).sum(axis=1, dtype=np.uint64)
    return out


def f2_rows(M):
    return keys_of(np.array([[int(x) % 2 for x in r] for r in M], dtype=np.int64))


def f2_act(rows, keys):
    out = np.zeros_like(keys)
    for i in range(56):
        out ^= ((keys >> np.uint64(i)) & np.uint64(1)) * rows[i]
    return out


def f2_inverse(M):
    n = len(M)
    A = [[int(x) % 2 for x in r] + [int(i == j) for j in range(n)] for i, r in enumerate(M)]
    for c in range(n):
        p = next(i for i in range(c, n) if A[i][c])
        A[c], A[p] = A[p], A[c]
        for i in range(n):
            if i != c and A[i][c]:
                A[i] = [x ^ y for x, y in zip(A[i], A[c])]
    return [r[n:] for r in A]


# ---------------------------------------------------------------- kernels
def load_kernels():
    so = HERE / "kernels.so"
    src = HERE / "kernels.c"
    if not so.exists() or so.stat().st_mtime < src.stat().st_mtime:
        cc = os.environ.get("CC", "cc")
        try:
            subprocess.run([cc, "-O3", "-fopenmp", "-shared", "-fPIC", "-o", str(so), str(src)], check=True)
        except subprocess.CalledProcessError:
            subprocess.run([cc, "-O3", "-shared", "-fPIC", "-o", str(so), str(src)], check=True)   # without OpenMP
    lib = ctypes.CDLL(str(so))
    P = ctypes.c_void_p
    lib.canon_setup.argtypes = [ctypes.c_int, P, ctypes.c_long, P, P]
    lib.canon_batch.argtypes = [ctypes.c_long, P, P, P]
    lib.maxip_batch.argtypes = [P, ctypes.c_long, P, ctypes.c_long, P, P, P]
    return lib


class Side:
    """One 56-dimensional side (A or B): Gram matrix, SL_2(29) generators on it, group tour for canonical forms."""

    def __init__(self, name, Gram, gens, lib):
        self.name, self.G, self.gens, self.lib = name, Gram, gens, lib
        self.Gi = np.array(Gram, dtype=np.int64)

    def tour(self):
        """All elements of S/{+-1} acting on F_2^56 (BFS), and an Euler tour of the BFS tree."""
        gr = [f2_rows(g) for g in self.gens]
        gi = [f2_rows(f2_inverse(g)) for g in self.gens]
        moves = gr + gi
        I = BITS.copy()
        seen = {I.tobytes(): 0}
        E, parent, pgen = [I], [-1], [-1]
        for e in range(10 ** 6):
            if e >= len(E):
                break
            for g in range(2):
                h = f2_act(moves[g], E[e])
                kb = h.tobytes()
                if kb not in seen:
                    seen[kb] = len(E)
                    E.append(h)
                    parent.append(e)
                    pgen.append(g)
        children = [[] for _ in E]
        for v in range(1, len(E)):
            children[parent[v]].append(v)
        tour, first, stack = [], [], [(0, iter(children[0]))]
        while stack:
            v, it = stack[-1]
            c = next(it, None)
            if c is None:
                stack.pop()
                if stack:
                    tour.append(pgen[v] + 2)
                    first.append(0)
                continue
            tour.append(pgen[c])
            first.append(1)
            stack.append((c, iter(children[c])))
        self.order = len(E)
        self._rows = np.array([m for M in moves for m in M], dtype=np.uint64)
        self._tour = np.array(tour, dtype=np.uint8)
        self._first = np.array(first, dtype=np.uint8)
        self.int_tour = tour, first

    def canon(self, keys):
        self.lib.canon_setup(4, self._rows.ctypes.data, len(self._tour), self._tour.ctypes.data, self._first.ctypes.data)
        keys = np.ascontiguousarray(keys, dtype=np.uint64)
        mn = np.zeros(len(keys), dtype=np.uint64)
        st = np.zeros(len(keys), dtype=np.uint32)
        self.lib.canon_batch(len(keys), keys.ctypes.data, mn.ctypes.data, st.ctypes.data)
        assert np.all(st > 0), "tour did not close"
        return mn, st

    def norms(self, V):
        out = np.empty(len(V), dtype=np.int64)
        for i in range(0, len(V), 1 << 18):
            v = np.asarray(V[i:i + (1 << 18)]).astype(np.int64)
            out[i:i + (1 << 18)] = np.einsum("ij,jk,ik->i", v, self.Gi, v)
        return out

    def set_min6(self, V6):
        self.m = len(V6)
        self.U = np.zeros((self.m, 64), dtype=np.int8)
        self.U[:, :56] = V6

    def maxip(self, W, chunk=4096):
        """max over u in the minimal vectors of |(w, u)|, for each row w of W (exact integers)."""
        out = np.zeros(len(W), dtype=np.int64)
        for i in range(0, len(W), chunk):
            w = np.asarray(W[i:i + chunk]).astype(np.int64)
            assert np.abs(w).max() < 2 ** 15
            Wp = np.zeros((len(w), 64), dtype=np.int16)
            Wp[:, :56] = w
            mx = np.zeros(len(w), dtype=np.int64)
            mwg = np.zeros(len(w), dtype=np.int64)
            self.lib.maxip_batch(self.Gi.ctypes.data, self.m, self.U.ctypes.data, len(w), Wp.ctypes.data,
                                 mx.ctypes.data, mwg.ctypes.data)
            assert mwg.max() < 2 ** 15
            out[i:i + chunk] = mx
        return out


# ---------------------------------------------------------------- steps
def step_frame(G, g1, g2, fr):
    say("step 1: the frame and the gluing map / 段 1: 枠と貼り合わせの写像")
    YA, YB, GA, GB = O(fr["YA"]), O(fr["YB"]), O(fr["GA"]), O(fr["GB"])
    phi, cX = [list(r) for r in fr["phi"]], O(fr["cX"])
    ok(det_bareiss(G) == 1 and all(G[i][i] % 2 == 0 for i in range(112)), "X: even, det 1")
    ok(np.array_equal(YA.dot(G).dot(YA.T), 2 * GA) and np.array_equal(YB.dot(G).dot(YB.T), 2 * GB)
       and not YA.dot(G).dot(YB.T).any(), "YA G YA^T = 2 GA, YB G YB^T = 2 GB, YA G YB^T = 0")
    ok(det_bareiss(GA) == 1 and det_bareiss(GB) == 1 and all(GA[i][i] % 2 == 0 and GB[i][i] % 2 == 0 for i in range(56)),
       "A, B: even unimodular of dimension 56")
    # X' = {(x YA + v YB)/2 : v ≡ x phi} lies in X: generators (e_i YA + phi_i YB)/2 (and YA, YB) have integer coordinates.
    ok(all(int(x) % 2 == 0 for i in range(56) for x in (YA[i] + O([phi[i]]).dot(YB)[0])),
       "(e_i YA + phi_i YB)/2 is in X for every i, so X' ⊂ X; det X' = 2^112/(2^56)^2 = 1 = det X, hence X' = X")
    Gi_A, Gi_B = inverse_unimodular(GA), inverse_unimodular(GB)
    gA, gB = [], []
    for g in (g1, g2):
        ok(np.array_equal(g.dot(G).dot(g.T), G), "generator preserves G")
        a = YA.dot(g).dot(G).dot(YA.T).dot(Gi_A) // 2
        b = YB.dot(g).dot(G).dot(YB.T).dot(Gi_B) // 2
        ok(np.array_equal(a.dot(YA), YA.dot(g)) and np.array_equal(b.dot(YB), YB.dot(g)),
           "generator preserves A' and B' (restriction is integral)")
        gA.append(a)
        gB.append(b)
    m2 = lambda M: [[int(x) % 2 for x in r] for r in M]
    f2mul = lambda P, Q: [[sum(P[i][k] & Q[k][j] for k in range(56)) % 2 for j in range(56)] for i in range(56)]
    ok(all(f2mul(m2(a), phi) == f2mul(phi, m2(b)) for a, b in zip(gA, gB)), "phi commutes with SL_2(29): gA phi = phi gB (mod 2)")
    ok(all(int(GA[i][i]) // 2 % 2 == int(O([phi[i]]).dot(GB).dot(O([phi[i]]).T)[0][0]) // 2 % 2 for i in range(56))
       and f2mul(f2mul(phi, m2(GB)), [list(r) for r in zip(*phi)]) == m2(GA),
       "phi preserves the quadratic form q(x) = (x,x)/2 mod 2 (basis values and polar form)")
    ok(len(f2_inverse(phi)) == 56, "phi is invertible")
    I = O(np.eye(112, dtype=int).tolist())
    c3 = cX.dot(cX).dot(cX)
    ok(np.array_equal(cX.dot(G).dot(cX.T), G) and np.array_equal(c3, I) and not np.array_equal(cX, I)
       and all(np.array_equal(cX.dot(g), g.dot(cX)) for g in (g1, g2)), "cX: automorphism of order 3 commuting with SL_2(29)")
    cA = YA.dot(cX).dot(G).dot(YA.T).dot(Gi_A) // 2
    cB = YB.dot(cX).dot(G).dot(YB.T).dot(Gi_B) // 2
    ok(np.array_equal(cA.dot(YA), YA.dot(cX)) and np.array_equal(cB.dot(YB), YB.dot(cX))
       and f2mul(m2(cA), phi) == f2mul(phi, m2(cB)), "cX preserves A', B'; cA phi = phi cB (mod 2)")
    return gA, gB, phi, cA


def run_enumerator(Gm, R):
    """Interval-arithmetic enumeration (enum_interval.c from the L_112 paper code) of the vectors of norm <= R."""
    n = len(Gm)
    A = [[Fraction(int(x)) for x in r] for r in Gm]
    D, V = [Fraction(0)] * n, [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        D[i] = A[i][i] - sum(V[k][i] ** 2 * D[k] for k in range(i))
        assert D[i] > 0
        V[i][i] = Fraction(1)
        for j in range(i + 1, n):
            V[i][j] = (A[i][j] - sum(V[k][i] * V[k][j] * D[k] for k in range(i))) / D[i]
    def iv(q):
        f = float(q)
        lo, hi = math.nextafter(f, -math.inf), math.nextafter(f, math.inf)
        assert lo <= q <= hi
        return f"{lo!r} {hi!r}"
    lines = [f"{n} {R}"] + [" ".join(str(int(x)) for x in r) for r in Gm] + [iv(d) for d in D]
    lines += [iv(V[i][j]) for i in range(n) for j in range(i + 1, n)]
    exe = HERE / "enum_interval"
    if not exe.exists():
        subprocess.run([os.environ.get("CC", "cc"), "-O2", "-std=c11", "-fno-fast-math", "-ffp-contract=off",
                        "-o", str(exe), str(HERE / "enum_interval.c"), "-lm"], check=True)
    out = subprocess.run([str(exe)], input="\n".join(lines) + "\n", capture_output=True, text=True, check=True).stdout
    assert out.rstrip().endswith("done")
    counts = {int(l.split("norm ")[1].split(":")[0]): int(l.split(":")[1]) for l in out.splitlines()
              if l.startswith("nonzero vectors of norm")}
    untab = [int(l.split(":")[1]) for l in out.splitlines() if l.startswith("untabulated")]
    nodes = [l for l in out.splitlines() if l.startswith("nodes")]
    return counts, untab, nodes


def expand(side, reps):
    """All vectors r h (h in S/{+-1}) for the representatives r, one of each +-pair after deduplication by class."""
    tour, first = side.int_tour
    gi = [inverse_unimodular(g.tolist()) for g in side.gens]
    moves = [np.array(m.tolist(), dtype=np.int64) for m in list(side.gens) + gi]
    cur = np.array(reps, dtype=np.int64)
    out = [cur.astype(np.int8)]
    for t, f in zip(tour, first):
        cur = cur @ moves[t]
        if f:
            assert np.abs(cur).max() < 128
            out.append(cur.astype(np.int8))
    assert np.array_equal(cur, np.array(reps, dtype=np.int64)), "tour does not return to the identity"
    allv = np.concatenate(out)
    k = keys_of(allv)
    uk, ui = np.unique(k, return_index=True)
    return allv[ui], uk


def main():
    ap = argparse.ArgumentParser(description="Verify min L112b = 10")
    ap.add_argument("--skip-min", action="store_true")
    ap.add_argument("--sample", type=int, default=0)
    ap.add_argument("--threads", type=int, default=0)
    a = ap.parse_args()
    if a.threads:
        os.environ["OMP_NUM_THREADS"] = str(a.threads)
    th = extremal_theta_56()
    ok(th[3] == 15590400 and th[4] == 36957286800, f"extremal theta series in dimension 56: q^3 {th[3]}, q^4 {th[4]}")
    G = O(read_matrices(ENTRY / "gram.txt")[0])
    gens = read_matrices(ENTRY / "generators.txt")
    g1, g2 = O(gens[0]), O(gens[1])
    fr = read_blocks(HERE / "data" / "frame.txt")
    gA, gB, phi, cA = step_frame(G, g1, g2, fr)
    lib = load_kernels()
    A = Side("A", fr["GA"], [np.array(g.tolist(), dtype=np.int64) for g in gA], lib)
    B = Side("B", fr["GB"], [np.array(g.tolist(), dtype=np.int64) for g in gB], lib)
    for s in (A, B):
        s.tour()
        ok(s.order == 12180, f"{s.name}: S/{{±1}} acts on {s.name}/2{s.name} with order 12180 (|SL_2(29)| / 2)")
    # control for the canonical form: the zero class is fixed by every element
    mn, st = A.canon(np.array([0], dtype=np.uint64))
    ok(int(st[0]) == 12180, "control: the zero class has stabilizer of order 12180")

    if not a.skip_min:
        say("step 2: min A = min B = 6 (interval enumeration, radius 4; about 20 minutes each)")
        for s in (A, B):
            counts, untab, nodes = run_enumerator(s.G, 4)
            ok(not counts and all(u == 0 for u in untab), f"{s.name}: no nonzero vector of norm <= 4 ({nodes[0] if nodes else ''})")
    else:
        say("step 2 skipped (--skip-min) / 段 2 を飛ばした")

    say("step 3: minimal vectors from the orbit representatives / 段 3: 最小ベクトル")
    for s in (A, B):
        reps = np.array(read_blocks(HERE / "data" / f"min6-reps-{s.name}.txt")["reps"], dtype=np.int64)
        V, k = expand(s, reps)
        nr = s.norms(V)
        ok(len(reps) == 656 and len(k) == th[3] // 2 and np.all(nr == 6),
           f"{s.name}: 656 representatives give {len(k)} distinct classes of norm-6 vectors (= {th[3]}/2): all minimal vectors")
        s.set_min6(V)
        s.keys6 = k
        s.reps6 = reps

    say("step 4: (6,6)")
    phi_rows = f2_rows(phi)
    phinv_rows = f2_rows(f2_inverse(phi))
    ok(len(np.intersect1d(f2_act(phi_rows, A.keys6), B.keys6)) == 0, "phi(classes of A(6)) ∩ classes of B(6) = ∅")

    say("step 5: odd cosets (6,6), (6,10), (10,6) / 段 5: 奇の類")
    oc = read_blocks(HERE / "data" / "odd-certificates.txt")
    for src, dst, rows, nm in ((A, B, phi_rows, "AB"), (B, A, phinv_rows, "BA")):
        w = np.array(oc[nm], dtype=np.int64)
        ok(np.array_equal(keys_of(w), f2_act(rows, keys_of(src.reps6))), f"{nm}: each certificate lies in its coset")
        ok(bool(np.all(np.isin(dst.norms(w), [14, 18]))), f"{nm}: norms are 14 or 18")
        ok(bool(np.all(dst.maxip(w) <= 6)), f"{nm}: |(w, u)| <= 6 for all minimal vectors u (656 x {dst.m})")

    say("step 6: the norm-8 orbit table of A / 段 6: ノルム 8 の軌道表")
    X8 = np.load(HERE / "assets" / "norm8-orbits-A.npz")["x"]
    ok(bool(np.all(A.norms(X8) == 8)), f"{len(X8)} representatives, all of norm 8")
    kx = keys_of(X8)
    m0, st = A.canon(kx)
    ok(len(np.unique(m0)) == len(X8), "canonical forms are distinct (distinct orbits; the class map is injective on norm 8 up to sign)")
    total = int((24360 // st.astype(np.int64)).sum())
    ok(total == th[4], f"sum of orbit sizes 24360/|stabilizer| = {total} = {th[4]}: the table is complete")

    say("step 7: (8,8) / 段 7")
    cr = f2_rows(cA)
    m1, _ = A.canon(f2_act(cr, kx))
    m2, _ = A.canon(f2_act(cr, f2_act(cr, kx)))
    grp = np.minimum(np.minimum(m0, m1), m2)
    ce = np.load(HERE / "assets" / "certificates-88.npz")
    idx, W = ce["idx"].astype(np.int64), ce["w"]
    ok(len(np.unique(idx)) == len(idx) and set(np.unique(grp[idx]).tolist()) == set(np.unique(grp).tolist()),
       f"the {len(idx)} certified representatives meet every orbit of the table up to cX (orbits O, O cX, O cX^2 share a minimum)")
    ok(np.array_equal(keys_of(W), f2_act(phi_rows, kx[idx])), "each certificate lies in its coset x phi")
    ok(bool(np.all(np.isin(B.norms(W), [12, 16, 20]))), "norms are 12, 16 or 20")
    sel = np.arange(len(W))
    if a.sample:
        sel = np.sort(np.random.default_rng(0).choice(len(W), size=min(a.sample, len(W)), replace=False))
        say(f"--sample {a.sample}: checking only a random sample (NOT a proof) / 抜き取り（証明ではない）")
    mx = np.zeros(len(sel), dtype=np.int64)
    t1 = time.time()
    for i in range(0, len(sel), 20000):
        mx[i:i + 20000] = B.maxip(W[sel[i:i + 20000]])
        el = time.time() - t1
        say(f"  {min(i + 20000, len(sel))}/{len(sel)} checked, max |(w,u)| so far {mx[:i + 20000].max()}, "
            f"estimated remaining {el / min(i + 20000, len(sel)) * (len(sel) - min(i + 20000, len(sel))) / 60:.0f} min")
    ok(bool(np.all(mx <= 6)), f"|(w, u)| <= 6 for all minimal vectors u of B ({len(sel)} certificates)")

    say("controls: wrong certificates must be rejected / 対照: 誤った証明書は落ちること")
    rng = np.random.default_rng(1)

    def first_with_ip(side, x, target):
        """A minimal vector u with (x, u) = target (scanning in chunks)."""
        xg = (side.Gi @ x).astype(np.float32)
        for i in range(0, side.m, 1 << 20):
            ip = np.rint(side.U[i:i + (1 << 20), :56].astype(np.float32) @ xg).astype(np.int64)
            hit = np.nonzero(ip == target)[0]
            if len(hit):
                return side.U[i + hit[0], :56].astype(np.int64)
        raise RuntimeError("no such minimal vector")
    bad = []
    for x in X8[rng.choice(len(X8), 50, replace=False)].astype(np.int64):
        u = first_with_ip(A, x, -3)
        bad.append(x + 2 * u)                      # in the coset of x (which contains x of norm 8); norm 8 - 12 + 24 = 20
    bad = np.array(bad)
    ok(bool(np.all(A.norms(bad) == 20)) and bool(np.all(A.maxip(bad) > 6)),
       "50 fake even certificates (norm 20, in cosets x + 2A that contain a norm-8 vector) are rejected by |(w,u)| <= 6")
    badodd = []
    for r in A.reps6[:50]:
        u = first_with_ip(A, r, -3)
        badodd.append(r + 2 * u)                   # norm 6 - 12 + 24 = 18, in the coset of r (norm 6)
    badodd = np.array(badodd)
    ok(bool(np.all(A.norms(badodd) == 18)) and bool(np.all(A.maxip(badodd) > 6)),
       "50 fake odd certificates (norm 18, in cosets r + 2A that contain a norm-6 vector) are rejected")

    print()
    if FAILED or a.sample or a.skip_min:
        print("FAILED" if FAILED else "PASSED (partial run: --sample / --skip-min; not the full verification)")
        for f in FAILED:
            print("  " + f)
        sys.exit(1 if FAILED else 0)
    print("PASSED: no vector of norm <= 8 in L112b (by the midpoint lemma, README §2); min L112b = 10.")


if __name__ == "__main__":
    main()
