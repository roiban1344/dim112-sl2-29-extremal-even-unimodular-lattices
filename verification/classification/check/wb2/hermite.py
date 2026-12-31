#!/usr/bin/env python3
"""arithmetic of the maximal order O of D_b and the constants of the Hermite argument
(rank-2 unimodular Hermitian O-lattice  =>  O _|_ O, without the class number of O).

Inputs: construction/W_b2/base-order.txt (Z-basis of O as 56x56 matrices on B0).  Run with SageMath.
Checked, exactly:
  (a) the norm form Q(x) = trd(x xbar) = 2 nrd(x) on O: Gram, det 9, positive definite, even;
      units = {x : nrd x = 1} by exhaustive enumeration in a box that provably contains them: 12 elements, a group;
  (b) trace dual O^sharp = {x : trd(x O) in Z}: [O^sharp : O] = 9, 3 O^sharp in O, O^sharp / O = (Z/3)^2,
      O^sharp is a left and a right O-module (two-sided);  det of (O^2, trd(x1 y1bar + x2 y2bar)) = 81;
  (c) the Hermite / Blichfeldt constants used: for an even positive definite Z-lattice of rank n and det d,
      min <= gamma_n d^(1/n);  (n, d) = (8, 81) and (4, 9); bounds < 4, so the minimum is 2.
"""
import hashlib
import itertools
import math
import time
from fractions import Fraction
from pathlib import Path

from sage.all import ZZ, QQ, matrix, identity_matrix, pi, gamma, sqrt, RealField

import sys
if not __debug__:
    sys.exit("assertions are needed: run without -O")

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "construction/W_b2"
T0 = time.time()


def say(*a):
    print(*a, f"  [{time.time() - T0:.0f} s]", flush=True)


def ints(path):
    return [int(t) for line in open(path) if not line.lstrip().startswith("#") for t in line.split()]


def main():
    f = D / "base-order.txt"
    say(f"sha256 {hashlib.sha256(open(f, 'rb').read()).hexdigest()}  construction/W_b2/base-order.txt")
    v = ints(f)
    O = [matrix(ZZ, 56, 56, v[k * 3136:(k + 1) * 3136]) for k in range(4)]
    trd = lambda d: QQ(d.trace()) / 28
    conj = lambda d: trd(d) * identity_matrix(QQ, 56) - d
    flat = matrix(QQ, [a.list() for a in O])
    coord = lambda d: flat.solve_left(matrix(QQ, [d.list()]))[0]
    # (a)
    N = matrix(ZZ, 4, 4, lambda i, j: ZZ(trd(O[i] * conj(O[j]))))
    say(f"(a) norm form Gram (trd(a_i abar_j)) det {N.det()}, positive definite {N.is_positive_definite()}, even {all(N[i, i] % 2 == 0 for i in range(4))}")
    assert N.det() == 9 and N.is_positive_definite()
    # exhaustive: c N c^T = 2  =>  |c_i| <= sqrt(2 (N^-1)_ii)   (Cauchy-Schwarz)
    Uu = N.LLL_gram()  # columns: new basis; Nr = Uu^T N Uu
    assert abs(Uu.det()) == 1
    Nr = Uu.transpose() * N * Uu
    Ni = Nr.inverse()
    B = [int(math.isqrt(int(2 * Ni[i, i])) + 1) for i in range(4)]
    say(f"    LLL-reduced norm form {Nr.rows()}; box for units in reduced coordinates: |c_i| <= {B}")
    units = []
    for c in itertools.product(*[range(-x, x + 1) for x in B]):
        cv = matrix(ZZ, [c])
        if (cv * Nr * cv.transpose())[0, 0] == 2:
            units.append(tuple((cv * Uu.transpose())[0]))
    say(f"    elements of reduced norm 1: {len(units)}")
    assert len(units) == 12
    U = [sum(ci * a for ci, a in zip(c, O)) for c in units]
    S = set(tuple(u.list()) for u in U)
    assert all(tuple((x * y).list()) in S for x in U for y in U)
    say("    they form a group of order 12 (closed under multiplication)")
    # (b)
    Tf = matrix(QQ, 4, 4, lambda i, j: trd(O[i] * O[j]))
    Sh = Tf.inverse()  # rows: coordinates (in the alpha basis) of the dual basis of O^sharp
    say(f"(b) [O^sharp : O] = |det trd(a_i a_j)| = {abs(Tf.det())}; 3*O^sharp integral: {(3 * Sh).denominator() == 1}")
    assert abs(Tf.det()) == 9 and (3 * Sh).denominator() == 1
    ed = (3 * Sh).change_ring(ZZ).elementary_divisors()
    say(f"    elementary divisors of 3 O^sharp in O: {ed}  (=> O^sharp/O = (Z/3)^2)")
    assert sorted(ed) == [1, 1, 3, 3]
    Shm = [sum(Sh[i, k] * O[k] for k in range(4)) for i in range(4)]
    for a in O:
        for s in Shm:
            for prod in (a * s, s * a):
                c = coord(prod)
                cs = Sh.solve_left(matrix(QQ, [list(c)]))
                assert cs.denominator() == 1
    say("    O^sharp is stable under left and right multiplication by O (two-sided ideal)")
    Gram2 = matrix(QQ, 8, 8, 0)
    Gram2.set_block(0, 0, N); Gram2.set_block(4, 4, N)
    say(f"    det of (O^2, trd(x1 y1bar + x2 y2bar)) = {Gram2.det()}")
    assert Gram2.det() == 81
    # (c)
    R = RealField(60)
    for n, d in ((8, 81), (4, 9)):
        blich = R(2 / pi * gamma(2 + n / 2) ** (2 / n))
        bound = blich * R(d) ** (R(1) / n)
        say(f"(c) n = {n}, det = {d}: Blichfeldt gamma_n <= {blich:.6f};  gamma_n d^(1/n) <= {bound:.6f} < 4: {bound < 4}")
        assert bound < 4
    say(f"    exact values used alternatively: gamma_8 = 2 -> 2*sqrt(3) = {R(2 * sqrt(3)):.6f};  gamma_4 = sqrt(2) -> sqrt(6) = {R(sqrt(6)):.6f};"
        f"  Hermite (4/3)^(3/2) sqrt(3) = {R((Fraction(4, 3)) ** 1.5 * sqrt(3)):.6f}")
    # exact inequality: Blichfeldt^4 * 3^... :  n=8: (2/pi)^4 * 120 * 9 < 256  <=>  pi^4 > 17280/256 = 67.5 ;  n=4: (2/pi)^2*6*3 < 16 <=> pi^2 > 4.5
    say(f"    exact form: n=8 needs pi^4 > {Fraction(17280, 256)} (pi^4 > 3^4 = 81); n=4 needs pi^2 > 9/2 (pi^2 > 9)")
    say("all checks passed")


if __name__ == "__main__":
    main()
