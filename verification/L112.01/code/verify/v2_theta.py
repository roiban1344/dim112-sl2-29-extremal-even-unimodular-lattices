"""V2. The extremal theta series of dimensions 56 and 112 in exact rational arithmetic (pure Python, no numpy). The proof uses
|L_6| = 15,590,400 and |L_8| = 36,957,286,800, the numbers that the orbit sizes of v3 and v4 must reach.

Run:  python3 code/verify/v2_theta.py [--out DIR]
"""
import argparse
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from lib import N6, N8, require  # noqa: E402
from lib.report import Report  # noqa: E402


# --- power series with integer coefficients, truncated below q^prec ---

def sigma(k, n):
    """Sum of the k-th powers of the divisors of n."""
    return sum(d ** k for d in range(1, n + 1) if n % d == 0)


def mul(a, b, prec):
    c = [0] * prec
    for i, x in enumerate(a[:prec]):
        if x:
            for j, y in enumerate(b[:prec - i]):
                c[i + j] += x * y
    return c


def power(a, e, prec):
    r = [1] + [0] * (prec - 1)
    for _ in range(e):
        r = mul(r, a, prec)
    return r


def e4(prec):
    """E_4 = theta of E_8 = 1 + 240 sum sigma_3(m) q^m."""
    return [1] + [240 * sigma(3, m) for m in range(1, prec)]


def delta(prec):
    """Delta = q prod (1 - q^m)^24."""
    p = [1] + [0] * (prec - 1)
    for m in range(1, prec):
        for _ in range(24):
            for i in range(prec - 1, m - 1, -1):
                p[i] -= p[i - m]
    return [0] + p[:prec - 1]


def extremal_theta(n, prec):
    """Coefficients a_0, a_1, ... (a_m = number of vectors of norm 2m) of the extremal theta series
    of dimension n (8 | n): the unique modular form of weight n/2 equal to 1 + O(q^(floor(n/24)+1)).
    """
    k, mu = n // 2, n // 24
    E, D = e4(prec), delta(prec)
    # Basis E_4^((k - 12j)/4) Delta^j = q^j + ..., triangular, so eliminate from the front.
    basis = [mul(power(E, (k - 12 * j) // 4, prec), power(D, j, prec), prec) for j in range(mu + 1)]
    f = [Fraction(x) for x in basis[0]]
    for j in range(1, mu + 1):
        c = f[j]
        f = [x - c * y for x, y in zip(f, basis[j])]
    require(all(x.denominator == 1 for x in f), "extremal theta series with non-integral coefficients")
    return [int(x) for x in f]


def main():
    ap = argparse.ArgumentParser(description="V2: extremal theta series")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    rep = Report("v2_theta", a.out)

    # --- used in the proof
    t56 = extremal_theta(56, 6)
    rep.value("extremal theta series, n = 56, a_0..a_5", t56)
    rep.check("n = 56: |L_6| = 15590400, |L_8| = 36957286800, |L_10| = 15284192071680",
              t56[:6] == [1, 0, 0, 15590400, 36957286800, 15284192071680])
    # The constants that v3-v7 use as |L_6| and |L_8| (lib.N6, lib.N8) are the coefficients derived here.
    rep.check("the constants lib.N6 and lib.N8 used by v3-v7 are these coefficients", (t56[3], t56[4]) == (N6, N8))

    prec = 8
    t112 = extremal_theta(112, prec)
    rep.value("extremal theta series, n = 112, a_0..a_6", t112[:7])
    rep.check("n = 112: 10888335360 vectors of norm 10, 247006775232000 of norm 12",
              t112[:7] == [1, 0, 0, 0, 0, 10888335360, 247006775232000])
    rep.finish()


if __name__ == "__main__":
    main()
