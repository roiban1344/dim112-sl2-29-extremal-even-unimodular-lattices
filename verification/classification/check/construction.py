#!/usr/bin/env python3
"""Rebuild the twelve W_b^2 lattices from their parts and compare with lattices/ (Python 3.11+, standard library only).

Parts (construction/W_b2/): the 56-dimensional lattice B0 (Gram b), S = SL_2(29) on B0, the maximal order O of the commutant,
and for each lattice a basis Bz of L in the coordinates of B0 _|_ B0 (given as 29 Bz) and the reduction U to the basis of gram.txt.

Checked, all in exact integer arithmetic:
  base:  b is even, symmetric, det b = 29^48;  C = (B0^#, 29 b), Gram 29 b^-1, is integral, even, det 29^8
         (C is Nebe's L_{56,6}; that identification is a written argument, not checked here);
         the generators of S preserve b; the basis of O commutes with S.
  each:  L is in the dual of B0 _|_ B0 (Bz bb integral); its Gram Bz bb Bz^T is integral, even, det 1
         (so L is even unimodular, and B0 _|_ B0 = (dual)^dual is contained in L^# = L: L is a gluing of two copies of B0);
         [L : B0 _|_ B0] = 29^48 (det Bz = 29^-48), i.e. L / (B0 _|_ B0) is a Lagrangian of the discriminant group;
         det U = +-1 and U^T (Bz bb Bz^T) U = lattices/<id>/gram.txt;
         S acting diagonally on B0 _|_ B0 is the pair of the first two generators in lattices/<id>/generators.txt.

Run:  python3 check/construction.py
"""
import hashlib
import sys
from fractions import Fraction
from pathlib import Path

if not __debug__:
    sys.exit("assertions are needed: run without -O")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "check"))
from check import det_bareiss, ok, FAILED  # noqa: E402

D = ROOT / "construction/W_b2"
# The twelve W_b^2 lattices, with their class index among the 231 classes of 29-adic Lagrangians (see lattices/NAMES.md).
WB2 = [
    ("L112.03", 63), ("L112.04", 66), ("L112.05", 137), ("L112.06", 139),                       # group II
    ("L112.07", 21), ("L112.08", 52), ("L112.09", 83), ("L112.10", 104), ("L112.11", 127), ("L112.12", 176),  # group III
    ("L112.13", 20), ("L112.14", 42),                                                            # group IV
]


def mats(path, n):
    vals = [int(t) for line in open(path) if not line.startswith("#") for t in line.split()]
    assert len(vals) % (n * n) == 0
    return [[vals[k * n * n + i * n:k * n * n + (i + 1) * n] for i in range(n)] for k in range(len(vals) // (n * n))]


def mul(A, B):
    Bt = list(zip(*B))
    return [[sum(a * b for a, b in zip(r, c)) for c in Bt] for r in A]


def T(A):
    return [list(r) for r in zip(*A)]


def blockdiag(A, B):
    n, m = len(A), len(B)
    return [r + [0] * m for r in A] + [[0] * n + r for r in B]


def inverse(A):
    """Exact inverse (Gauss–Jordan over the rationals)."""
    n = len(A)
    M = [[Fraction(x) for x in r] + [Fraction(int(i == j)) for j in range(n)] for i, r in enumerate(A)]
    for k in range(n):
        p = next(i for i in range(k, n) if M[i][k] != 0)
        M[k], M[p] = M[p], M[k]
        piv = M[k][k]
        M[k] = [x / piv for x in M[k]]
        for i in range(n):
            if i != k and M[i][k] != 0:
                f = M[i][k]
                M[i] = [x - f * y for x, y in zip(M[i], M[k])]
    return [r[n:] for r in M]


def main():
    for line in open(D / "SHA256SUMS"):
        h, name = line.split()
        ok(hashlib.sha256((D / name).read_bytes()).hexdigest() == h, f"SHA-256 of construction/W_b2/{name}")
    print("base B0")
    b = mats(D / "base-gram.txt", 56)[0]
    ok(b == T(b) and all(b[i][i] % 2 == 0 for i in range(56)), "b is symmetric and even")
    ok(det_bareiss(b) == 29 ** 48, "det b = 29^48")
    bi = inverse(b)
    C = [[29 * x for x in r] for r in bi]
    integral = all(x.denominator == 1 for r in C for x in r)
    ok(integral and all(C[i][i] % 2 == 0 for i in range(56)), "C = (B0^#, 29 b): Gram 29 b^-1 is integral and even")
    ok(integral and det_bareiss([[int(x) for x in r] for r in C]) == 29 ** 8, "det C = 29^8")
    S = mats(D / "base-S.txt", 56)
    ok(all(mul(mul(g, b), T(g)) == b for g in S), f"the {len(S)} generators of S preserve b")
    Ord = mats(D / "base-order.txt", 56)
    ok(all(mul(o, g) == mul(g, o) for o in Ord for g in S), f"the {len(Ord)} basis elements of O commute with S")
    bb = blockdiag(b, b)
    SS = [blockdiag(g, g) for g in S]
    for lid, cls in WB2:
        print(f"{lid} (class {cls})")
        Z = mats(D / f"{lid}-basis.txt", 112)[0]                     # Z = 29 Bz
        U = mats(D / f"{lid}-lll.txt", 112)[0]
        Zbb = mul(Z, bb)
        ok(all(x % 29 == 0 for r in Zbb for x in r), "L is in the dual of B0 _|_ B0 (Bz bb integral)")
        G841 = mul(Zbb, T(Z))
        okG = all(x % 841 == 0 for r in G841 for x in r)
        G = [[x // 841 for x in r] for r in G841]
        ok(okG and all(G[i][i] % 2 == 0 for i in range(112)), "Gram Bz bb Bz^T is integral and even")
        ok(det_bareiss(G) == 1, "det = 1 (so B0 _|_ B0 is contained in L)")
        ok(abs(det_bareiss(Z)) == 29 ** 64, "[L : B0 _|_ B0] = 29^48 (det 29 Bz = 29^64)")
        ok(abs(det_bareiss(U)) == 1, "det U = +-1")
        gram = mats(ROOT / "lattices" / lid / "gram.txt", 112)[0]
        UT = T(U)
        ok(mul(mul(UT, G), U) == gram, f"U^T G U = lattices/{lid}/gram.txt")
        gens = mats(ROOT / "lattices" / lid / "generators.txt", 112)
        UTZ = mul(UT, Z)                                             # rows: the basis of gram.txt, times 29, in B0 _|_ B0
        ok(all(mul(gens[k], UTZ) == mul(UTZ, SS[k]) for k in range(2)),
           "the first two generators are S acting diagonally on B0 _|_ B0")
    print("ALL PASSED" if not FAILED else f"{len(FAILED)} FAILED")
    sys.exit(1 if FAILED else 0)


if __name__ == "__main__":
    main()
