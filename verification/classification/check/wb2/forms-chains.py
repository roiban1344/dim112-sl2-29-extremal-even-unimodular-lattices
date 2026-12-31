#!/usr/bin/env python3
"""B0 (56-dim, W_b), its form b, the maximal order O, the 29-adic chain M > M' = 29 M^# > 29 M,
and the image of the group ring on both chains (dimension 784).

All checks are exact (integers, rationals, finite fields).  Inputs: construction/W_b2/base-{gram,S,order}.txt
(the published parts).  Run with SageMath:  sage -python check/wb2/forms-chains.py  (about 5 minutes).

Checked:
  (a) b symmetric, even, positive definite, det b = 29^48; Smith form of b = 1^8 29^48, so B0^#/B0 = F_29^48;
  (b) g1, g2 integral, det +-1, g b g^T = b;
  (c) O: alpha_0 = 1, the alpha_i commute with g1, g2, the Z-span is closed under multiplication and saturated in
      M_56(Z); the commutant of <g1, g2> in M_56(F_101) has dimension 4 (so over Q it is the 4-dim algebra D = O (x) Q,
      and End_S(B0) = D cap M_56(Z) = O);
      trd = Tr/28; d b = b dbar^T for d in O (dbar = trd(d) - d): the adjoint involution of b on D is the canonical one;
      the norm form (Gram trd(alpha_i alphabar_j) = 2 nrd) is positive definite with det 9, det trd(alpha_i alpha_j) = -9;
  (d) image of F_p S in End(B0/pB0): dimension 784 for p = 2, 3, 5, 7  (used for the Morita reduction at p != 29);
  (e) p = 29: C = 29 b^-1 is integral (basis of B0' = 29 B0^#), [B0 : B0'] = 29^8, g' = C g C^-1 integral;
      image of F_29 S on B0/29B0: 688; on B0'/29B0': 688; on both together: 784.
"""
import hashlib
import sys
import time
from pathlib import Path

from sage.all import ZZ, QQ, GF, matrix, identity_matrix, factor

if not __debug__:
    sys.exit("assertions are needed: run without -O")

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "construction/W_b2"
T0 = time.time()


def say(*a):
    print(*a, f"  [{time.time() - T0:.0f} s]", flush=True)


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def ints(path):
    return [int(t) for line in open(path) if not line.lstrip().startswith("#") for t in line.split()]


def mats(path, n):
    v = ints(path)
    assert len(v) % (n * n) == 0
    return [matrix(ZZ, n, n, v[k * n * n:(k + 1) * n * n]) for k in range(len(v) // (n * n))]


def load():
    files = ["base-gram.txt", "base-S.txt", "base-order.txt"]
    for f in files:
        say(f"sha256 {sha(D / f)}  construction/W_b2/{f}")
    (b,) = mats(D / "base-gram.txt", 56)
    gens = mats(D / "base-S.txt", 56)
    O = mats(D / "base-order.txt", 56)
    return b, gens, O


def trd(d):
    return QQ(d.trace()) / 28


def conj(d):
    return trd(d) * identity_matrix(QQ, 56) - d


def algebra_dim(gens_blocks, p, cap=10 ** 6):
    """dim of the F_p-span of all words in the generators (the image of F_p S), elements = tuples of blocks."""
    F = GF(p)
    gb = [tuple(x.change_ring(F) for x in g) for g in gens_blocks]
    one = tuple(identity_matrix(F, x.nrows()) for x in gb[0])

    def vec(el):
        out = []
        for x in el:
            out += x.list()
        return out

    basis = matrix(F, [vec(one)])
    frontier = [one]
    while frontier:
        cand = [tuple(a * g for a, g in zip(el, gg)) for el in frontier for gg in gb]
        big = basis.stack(matrix(F, [vec(c) for c in cand]))
        piv = big.pivot_rows()
        k = basis.nrows()
        assert tuple(piv[:k]) == tuple(range(k))
        new = [i - k for i in piv if i >= k]
        frontier = [cand[i] for i in new]
        basis = big.matrix_from_rows(piv)
        if basis.nrows() > cap:
            break
    return basis.nrows()


def main():
    b, gens, O = load()
    g1, g2 = gens
    # (a)
    assert b == b.transpose()
    assert all(b[i, i] % 2 == 0 for i in range(56))
    say(f"(a) b symmetric, even; det b = {factor(b.det())}; positive definite: {b.is_positive_definite()}")
    ed = b.elementary_divisors()
    say(f"    Smith form of b: {sorted(set((e, ed.count(e)) for e in ed))}")
    assert b.det() == 29 ** 48 and b.is_positive_definite()
    assert ed.count(1) == 8 and ed.count(29) == 48
    # (b)
    for g in gens:
        assert g * b * g.transpose() == b and abs(g.det()) == 1
    say("(b) g1, g2 integral, det +-1, preserve b")
    # (c)
    assert O[0] == identity_matrix(ZZ, 56)
    for a in O:
        for g in gens:
            assert a * g == g * a
    flat = matrix(ZZ, [a.list() for a in O])
    assert flat.elementary_divisors() == [1, 1, 1, 1], "Z-span of O not saturated in M_56(Z)"
    flatQ = flat.change_ring(QQ)
    for a in O:
        for c in O:
            coeff = flatQ.solve_left(matrix(QQ, [(a * c).list()]))
            assert coeff.denominator() == 1
    say("(c) O: alpha_0 = 1, commutes with S, closed under multiplication (integral structure constants), saturated in M_56(Z)")
    # commutant dimension mod 101 (upper bound for the dimension over Q)
    F = GF(101)
    eqs = []
    n = 56
    for g in gens:
        gF = g.change_ring(F)
        # X g - g X = 0 ; unknowns X[i,j] -> index i*n+j; (Xg)[i,k] = sum_j X[i,j] g[j,k]; (gX)[i,k] = sum_j g[i,j] X[j,k]
        I = identity_matrix(F, n)
        # vec(X) row-major: vec(X g) = vec(X) (I (x) g) ; vec(g X) = vec(X) (g^T (x) I)
        eqs.append(I.tensor_product(gF) - gF.transpose().tensor_product(I))
    Mbig = eqs[0].augment(eqs[1])
    cdim = Mbig.nrows() - Mbig.rank()
    say(f"    commutant of S in M_56(F_101): dimension {cdim}")
    assert cdim == 4
    for a in O:
        assert a * b == b * conj(a).transpose(), "adjoint involution is not the canonical one"
    say("    d b = b dbar^T for the basis of O: b(x d, y) = b(x, y dbar)")
    Nf = matrix(QQ, 4, 4, lambda i, j: trd(O[i] * conj(O[j])))
    Tf = matrix(QQ, 4, 4, lambda i, j: trd(O[i] * O[j]))
    assert Nf.denominator() == 1 and Tf.denominator() == 1
    say(f"    trd values integral; norm form Gram trd(a_i abar_j) = {Nf.rows()}, det {Nf.det()}, pos. def. {Nf.is_positive_definite()}")
    say(f"    det trd(a_i a_j) = {Tf.det()}  (reduced discriminant 3)")
    assert Nf.det() == 9 and Tf.det() == -9 and Nf.is_positive_definite()
    # (d) p != 29
    for p in (2, 3, 5, 7):
        d = algebra_dim([(g1,), (g2,)], p)
        say(f"(d) p = {p}: image of F_p S in End(B0/pB0) has dimension {d}")
        assert d == 784
    # (e) p = 29
    C = 29 * b.inverse()
    assert C.denominator() == 1
    C = C.change_ring(ZZ)
    say(f"(e) C = 29 b^-1 integral; [B0 : 29 B0^#] = |det C| = {factor(abs(C.det()))}")
    assert abs(C.det()) == 29 ** 8
    Ci = C.inverse()
    gp = []
    for g in gens:
        h = C * g * Ci
        assert h.denominator() == 1
        gp.append(h.change_ring(ZZ))
    d1 = algebra_dim([(g1,), (g2,)], 29)
    d2 = algebra_dim([(gp[0],), (gp[1],)], 29)
    d12 = algebra_dim([(g1, gp[0]), (g2, gp[1])], 29)
    say(f"    image of F_29 S on B0/29B0: {d1};  on B0'/29B0': {d2};  on both: {d12}")
    assert (d1, d2, d12) == (688, 688, 784)
    say("all checks passed")


if __name__ == "__main__":
    sys.exit(main())
