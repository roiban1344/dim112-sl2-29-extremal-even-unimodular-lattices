"""V5. F5a: min(r_j tau + 2L) >= 14 for the 656 representatives r_j of F2, by odd bounding
representatives.

For each j, row j of certificates/odd_bounding.npz is a vector w0 with
  (a) w0 - r_j tau has even coordinates (w0 lies in the class r_j tau + 2L);
  (b) <w0, w0> is 14 or 18;
  (c) |<w0, u>| <= 6 for every minimal vector u of L (all 15,590,400, expanded from F2).
By the midpoint lemma the class then contains no vector of norm 6 or 10, i.e. its minimum is >= 14.
This settles the collision types (6,6) and (6,10); the type (10,6) is the same as (6,10)
because tau^2 = -5 is the identity modulo 2.

Exactness: (a), (b) in int64; (c) in float32 with the exactness bound checked (lib.shells).

Run time: about 2 minutes. Memory: about 2 GB.

Run:  python3 code/verify/v5_odd_bounding.py [--data DIR] [--certificates DIR] [--out DIR]
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from lib import certs, data, exact, group, shells  # noqa: E402
from lib.report import Report  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description="V5: F5a (odd-class certificates)")
    ap.add_argument("--data", default=None)
    certs.add_arguments(ap)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    rep = Report("v5_odd_bounding", a.out)

    G = data.gram(a.data)
    t = data.tau(a.data)
    S = group.sl2_29_mod_sign(data.generators(a.data))
    R6 = certs.load("min_reps.npz", "reps", a.certificates).astype(np.int64)
    W = certs.load("odd_bounding.npz", "w0", a.certificates).astype(np.int64)
    rep.check("one certificate per representative r_j (656)", W.shape == R6.shape == (656, 56))

    rep.check("tau^2 = -I modulo 2 (so the types (6,10) and (10,6) coincide)",
              ((exact.i64_matmul(t, t) + np.eye(56, dtype=np.int64)) % 2 == 0).all())
    rep.check("(a) w0 - r_j tau has even coordinates", ((W - exact.i64_matmul(R6, t)) % 2 == 0).all())
    norms = exact.norms(W, G)
    rep.value("(b) norms {norm: count}", {int(k): int(v) for k, v in zip(*np.unique(norms, return_counts=True))})
    rep.check("(b) every <w0, w0> is 14 or 18", np.isin(norms, (14, 18)).all())

    mv = shells.MinimalVectors(G, R6, S)
    rep.log(f"expanded {2 * mv.count} minimal vectors")
    m = mv.max_abs_inner(W)
    table = {}
    for nn, mx in zip(norms.tolist(), m.tolist()):
        table[f"norm {nn}, max {mx}"] = table.get(f"norm {nn}, max {mx}", 0) + 1
    rep.value("(norm, max |<w0, u>|) -> count", dict(sorted(table.items())))
    rep.check("(c) max |<w0, u>| <= 6 over all minimal vectors u, for all 656", (m <= 6).all())
    rep.finish()


if __name__ == "__main__":
    main()
