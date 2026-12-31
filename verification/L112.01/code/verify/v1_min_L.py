"""V1. F1: min L = 6, by an enumeration that cannot miss vectors.

Steps:
  1. Read the basis change U (certificates/reduction_L.txt), check exactly that det U = +-1,
     and compute G' = U G U^T in integers. (How U was found — BKZ-40 in floating point — does not matter: any unimodular U gives the same lattice.)
  2. Compute G' = V^T diag(D) V exactly over the rationals.
  3. Replace each D_i and V_ij by the interval [nextbelow(f), nextabove(f)] around its nearest
     double f. Python's float(Fraction) rounds to nearest, so the true value lies inside.
  4. Run enum_interval.c with radius 4. It reports every nonzero vector of norm <= 4.
  Since L is even with det 1 and dimension 56, min L <= 6 (Siegel's bound 2 floor(56/24) + 2);
  "no nonzero vector of norm <= 4" therefore means min L = 6.

Positive controls (same code path): E_8 at radius 2 (240 vectors), the Leech lattice at radius 4
(196,560 of norm 4, none of norm 2), and Leech + Leech + E_8 at radius 4 (240 and 395,280). These detect gross
errors but not the removal of the outward rounding. Two further controls:
E_8 in 5 skewed bases at radius 4 (large entries, so that the rounding matters; removing the outward rounding
loses vectors here), and 60 random positive definite forms of dimension 2-5 compared with exhaustive search, including vectors of
norm exactly equal to the radius (lib/enumerate.py: skewed_basis_mismatches, random_forms_mismatches).

The input of the enumerator (steps 2, 3), its compilation and the parsing of its output are in
lib/enumerate.py, shared with the other users of the enumerator. The enumerator is recompiled on every run.

Run time: about 34 minutes (8.5 x 10^9 nodes) on one core; controls take seconds.

Run:  python3 code/verify/v1_min_L.py [--controls-only] [--data DIR] [--certificates DIR] [--out DIR]
Requires a C compiler with 128-bit integers (gcc or clang; $CC, else cc, gcc, clang).
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from lib import certs, data, exact  # noqa: E402
from lib import enumerate as exact_enum  # noqa: E402
from lib.report import Report  # noqa: E402

E8 = np.array([  # Gram matrix of E_8 (a reduced basis)
    [2, 1, 1, -1, 1, 1, 1, 1], [1, 2, 1, 0, 1, 1, 0, 1], [1, 1, 2, -1, 1, 0, 1, 1], [-1, 0, -1, 2, 0, 0, -1, -1],
    [1, 1, 1, 0, 2, 0, 0, 0], [1, 1, 0, 0, 0, 2, 0, 1], [1, 0, 1, -1, 0, 0, 2, 1], [1, 1, 1, -1, 0, 1, 1, 2]], dtype=np.int64)


def enumerate_short(exe, G, radius, rep, name):
    """Run the enumerator on the Gram matrix G; returns {norm: count} and the node count.
    lib.enumerate.run_enumerator checks that the enumerator finished and that no vector fell outside its table.
    """
    res = exact_enum.run_enumerator(exe, G, radius)
    rep.value(f"{name}: nodes", res["nodes"])
    rep.value(f"{name}: nonzero vectors by norm", res["counts"])
    return res["counts"], res["nodes"]


def main():
    ap = argparse.ArgumentParser(description="V1: F1 (min L = 6)")
    ap.add_argument("--controls-only", action="store_true")
    ap.add_argument("--data", default=None)
    certs.add_arguments(ap)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    rep = Report("v1_min_L" + ("_controls" if a.controls_only else ""), a.out)
    exe = exact_enum.compile_enumerator(os.path.join(rep.out_dir, "build"), force=True)

    # Positive controls.
    leech = data.read_integers(os.path.join(HERE, "controls", "leech.txt")).reshape(24, 24)
    c, _ = enumerate_short(exe, E8, 2, rep, "E8, radius 2")
    rep.check("E8: exactly 240 vectors of norm 2", c == {2: 240})
    c, _ = enumerate_short(exe, leech, 4, rep, "Leech, radius 4")
    rep.check("Leech: exactly 196560 vectors of norm 4 and none of norm 2", c == {4: 196560})
    Z = lambda p, q: np.zeros((p, q), dtype=np.int64)  # noqa: E731
    big = np.block([[leech, Z(24, 24), Z(24, 8)], [Z(24, 24), leech, Z(24, 8)], [Z(8, 24), Z(8, 24), E8]])
    c, _ = enumerate_short(exe, big, 4, rep, "Leech + Leech + E8, radius 4")
    rep.check("Leech + Leech + E8: 240 of norm 2 and 395280 = 2 x 196560 + 2160 of norm 4",
              c == {2: 240, 4: 395280})
    bad = exact_enum.skewed_basis_mismatches(exe, E8, 4, {2: 240, 4: 2160})
    rep.check("E8 in 5 skewed bases (large entries), radius 4: 240 of norm 2 and 2160 of norm 4 in each", bad == 0)
    bad, found, edge = exact_enum.random_forms_mismatches(exe)
    rep.value("60 random forms: +- pairs found by exhaustive search, of which of norm equal to the radius", [found, edge])
    rep.check("60 random forms of dimension 2-5: the enumerator finds exactly the vectors of exhaustive search", bad == 0)
    if a.controls_only:
        rep.finish()
        return

    # L.
    G = data.gram(a.data)
    U = certs.load_matrix("reduction_L.txt", 56, a.certificates)
    rep.check("reduction_L.txt: det U = +-1", abs(exact.det_bareiss(U)) == 1)
    Gr = exact.i64_matmul(exact.i64_matmul(U, G), U.T)
    rep.value("diagonal of U G U^T (norms of the reduced basis)", sorted(set(int(v) for v in np.diag(Gr))))
    c, nodes = enumerate_short(exe, Gr, 4, rep, "L, radius 4")
    rep.check("L has no nonzero vector of norm <= 4, hence min L = 6", c == {})
    rep.finish()


if __name__ == "__main__":
    main()
