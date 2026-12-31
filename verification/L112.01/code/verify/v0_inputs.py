"""V0. Basic facts F0 and F4 about the input data.

Checks:
  L    G is symmetric with even diagonal, det G = 1, and G is positive definite:
       L is an even unimodular lattice of dimension 56.
  F4   g1, g2 preserve G (g G g^T = G); they generate a group of order 24,360 that contains -I;
       g1, g2 commute with tau; tau^2 = -5 I; tau G tau^T = 5 G; and tau G is antisymmetric
       (tau* = -tau).
  F0   L_112 = {(x, x tau + 2y)/sqrt2}: with B = [[I, tau], [0, 2I]], the matrix B diag(G, G) B^T / 2
       is integral and equals G_112 = [[3G, tau G], [(tau G)^T, 2G]]; it is even, has
       determinant 1 and is positive definite.
  data construction/reduction.txt is an integer matrix U with det U = +-1 and
       U G_112 U^T = lattices/L112.01/gram.txt, so the distributed Gram matrix describes the same lattice.
  sym  the diagonal action of g1, g2 preserves L_112 (so SL_2(29) acts on L_112; not needed for the minimum of L_112).

Exactness: integer arithmetic only (numpy int64 with overflow guards, Python integers for
determinants and the rational LDL decomposition).

Run time: about 20 seconds. Memory: below 1 GB.

Run:  python3 code/verify/v0_inputs.py [--data DIR] [--certificates DIR] [--out DIR]
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from lib import certs, data, exact, group  # noqa: E402
from lib.report import Report  # noqa: E402


def is_even_symmetric(M):
    return (M == M.T).all() and (np.diag(M) % 2 == 0).all()


def main():
    ap = argparse.ArgumentParser(description="V0: basic facts F0, F4")
    ap.add_argument("--data", default=None)
    certs.add_arguments(ap)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    rep = Report("v0_inputs", a.out)

    G = data.gram(a.data)
    g1, g2 = data.generators(a.data)
    t = data.tau(a.data)
    I = np.eye(56, dtype=np.int64)
    mm = exact.i64_matmul

    # --- L ---
    rep.check("G is symmetric with even diagonal", is_even_symmetric(G))
    rep.check("det G = 1", exact.det_bareiss(G) == 1)
    rep.check("G is positive definite (exact rational LDL decomposition)", exact.is_positive_definite(G))

    # --- F4 ---
    for name, g in (("g1", g1), ("g2", g2)):
        rep.check(f"{name} G {name}^T = G", (mm(mm(g, G), g.T) == G).all())
        rep.check(f"{name} tau = tau {name}", (mm(g, t) == mm(t, g)).all())
    rep.check("tau^2 = -5 I", (mm(t, t) == -5 * I).all())
    rep.check("tau G tau^T = 5 G", (mm(mm(t, G), t.T) == 5 * G).all())
    rep.check("tau G is antisymmetric (tau* = -tau)", (mm(t, G) == -mm(t, G).T).all())
    E = group.enumerate_group([g1, g2])
    rep.value("order of <g1, g2>", len(E))
    rep.check("|<g1, g2>| = 24360", len(E) == group.ORDER)
    rep.check("-I is in <g1, g2>", any((e == -I).all() for e in E))
    del E

    # --- F0 ---
    Z = np.zeros((56, 56), dtype=np.int64)
    B = np.block([[I, t], [Z, 2 * I]])
    B2 = mm(mm(B, np.block([[G, Z], [Z, G]])), B.T)
    rep.check("B diag(G, G) B^T has even entries", (B2 % 2 == 0).all())
    G112 = B2 // 2
    rep.check("B diag(G, G) B^T / 2 equals G_112 = [[3G, tau G], [(tau G)^T, 2G]]", (G112 == data.gram_112(G, t)).all())
    rep.check("G_112 is symmetric with even diagonal", is_even_symmetric(G112))
    rep.check("det G_112 = 1", exact.det_bareiss(G112) == 1)
    rep.check("G_112 is positive definite (exact rational LDL decomposition)", exact.is_positive_definite(G112))

    # --- the distributed reduced Gram matrix ---
    U = data.reduction_112(a.data)
    rep.check("construction/reduction.txt: det U = +-1", abs(exact.det_bareiss(U)) == 1)
    rep.check("U G_112 U^T = lattices/L112.01/gram.txt", (mm(mm(U, G112), U.T) == data.gram_112_reduced(a.data)).all())

    # --- the diagonal action on L_112 (rows of B are a basis of sqrt2 L_112 in L + L) ---
    # g acts on L_112 iff M = B diag(g, g) B^{-1} is integral; then M G_112 M^T = G_112 says it is an isometry.
    # B^{-1} = [[I, -tau/2], [0, I/2]], so 2 B^{-1} = [[2I, -tau], [0, I]] is integral.
    for name, g in (("g1", g1), ("g2", g2)):
        Dg = np.block([[g, Z], [Z, g]])
        Binv2 = np.block([[2 * I, -t], [Z, I]])                    # 2 B^{-1}
        M2 = mm(mm(B, Dg), Binv2)
        ok = (M2 % 2 == 0).all() and (mm(mm(M2 // 2, G112), (M2 // 2).T) == G112).all()
        rep.check(f"diag({name}, {name}) preserves L_112 and its Gram matrix", ok)
    rep.finish()


if __name__ == "__main__":
    main()
