"""Exact check that lattices/L112.01/gram.txt is the lattice L_tau (Python 3, standard library only).

L_tau = {(x, x tau + 2y)/sqrt2 : x, y in L56}.  Checks: tau G tau^T = 5G, tau^2 = -5I,
the two generators preserve G and commute with tau, U is unimodular, and
U M U^T equals the Gram matrix of L112.01, where M is the Gram matrix of the
basis (e_i, e_i tau)/sqrt2, (0, 2e_i)/sqrt2.
"""
from fractions import Fraction
from pathlib import Path

import sys
if not __debug__:
    sys.exit("assertions are needed: run without -O")

H = Path(__file__).resolve().parent
D = H.parents[1] / "lattices" / "L112.01"


def read(path):
    return [list(map(int, l.split())) for l in path.read_text().splitlines()
            if l.strip() and not l.startswith("#")]


def mul(a, b):
    bt = list(zip(*b))
    return [[sum(x * y for x, y in zip(r, c)) for c in bt] for r in a]


def tr(a):
    return [list(r) for r in zip(*a)]


def det(a):
    n, m, prev, sign = len(a), [r[:] for r in a], 1, 1
    for k in range(n):
        if m[k][k] == 0:
            p = next(i for i in range(k + 1, n) if m[i][k])
            m[k], m[p], sign = m[p], m[k], -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]) // prev
        prev = m[k][k]
    return sign * prev


def main():
    c = H / "construction"
    G, t = read(c / "L56_gram.txt"), read(c / "tau.txt")
    gens = read(c / "L56_generators.txt")
    U, target = read(c / "reduction.txt"), read(D / "gram.txt")
    n = 56
    assert mul(mul(t, G), tr(t)) == [[5 * x for x in r] for r in G], "tau G tau^T = 5G"
    assert mul(t, t) == [[-5 * (i == j) for j in range(n)] for i in range(n)], "tau^2 = -5"
    for s in (0, n):
        g = gens[s:s + n]
        assert mul(mul(g, G), tr(g)) == G, "generator preserves G"
        assert mul(g, t) == mul(t, g), "generator commutes with tau"
    tG = mul(t, G)
    M = [[3 * G[i][j] for j in range(n)] + tG[i] for i in range(n)]
    M += [[tG[j][i] for j in range(n)] + [2 * x for x in G[i]] for i in range(n)]
    assert abs(det(U)) == 1, "U unimodular"
    assert mul(mul(U, M), tr(U)) == target, "U M U^T = gram"
    print("L112.01 = L_tau: PASSED")


if __name__ == "__main__":
    main()
