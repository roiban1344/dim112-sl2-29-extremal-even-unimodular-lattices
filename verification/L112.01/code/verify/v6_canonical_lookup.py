"""V6. F5b by canonical forms: no class x_i u_k tau + 2L contains a vector of norm 8. Also the type (6,6) by the same method.

Assuming F3, a class c contains a vector of norm 8 iff can(c) is in
K_8 = { can(x_i u_k + 2L) }. V4 computes K_8 and writes it to out/K8.npy; this script reads it after
checking its SHA-256 and the input hashes against out/v4_norm8_orbits.json (a passed V4 run).
For every one of the 1,527,984 pairs (i, k) we compute can(x_i u_k tau + 2L) and look it up.

Similarly, with K_6 = { can(r_j + 2L) } (F2), no class r_j tau + 2L contains a vector of norm 6
(type (6,6); F5a already covers it, this is a second method).

Positive controls: for tau replaced by a random element s_j of S, every class r_j s_j + 2L is in K_6
(this tests the look-up and the invariance of canonical forms under S); for tau replaced by the
identity, every x_i u_k + 2L of the first block for each k is in K_8 (K_8 comes from V4).

Exactness: integer arithmetic only.
Run time: about 24 minutes (after V4). Memory: about 2 GB.

Run:  python3 code/verify/v6_canonical_lookup.py [--data DIR] [--certificates DIR] [--out DIR]
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from lib import certs, data, exact, group, mod2  # noqa: E402
from lib.report import Report, load_output_of  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description="V6: F5b by canonical forms")
    ap.add_argument("--data", default=None)
    certs.add_arguments(ap)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    rep = Report("v6_canonical_lookup", a.out)

    t = data.tau(a.data)
    S = group.sl2_29_mod_sign(data.generators(a.data))
    R6 = certs.load("min_reps.npz", "reps", a.certificates).astype(np.int64)
    X = certs.load("norm8_reps.npz", "reps", a.certificates).astype(np.int64)
    U = certs.load("centralizer.npz", "units", a.certificates).astype(np.int64)
    K8 = load_output_of(rep, "v4_norm8_orbits", "K8.npy", certs.file_hashes(certs.K8_INPUTS, a.certificates))
    rep.check("K_8 from V4 has 1517130 entries", len(K8) == 1517130)
    mm = exact.i64_matmul

    can = mod2.Canonical(S)
    can.self_test(S, np.random.default_rng(3))
    rep.check("tau commutes with g1, g2 modulo 2 (so can(x tau) depends only on the orbit of x)",
              all(((mm(g, t) - mm(t, g)) % 2 == 0).all() for g in data.generators(a.data)))

    # Type (6,6) and the positive control on L_6.
    K6 = np.unique(can.canon(mod2.pack(R6)))
    c66 = can.canon(mod2.pack(mm(R6, t)))
    idx = np.random.default_rng(4).integers(0, len(S), size=len(R6))
    RS = np.concatenate([mm(R6[j:j + 1], S[s].astype(np.int64)) for j, s in enumerate(idx)])
    rep.check("positive control: every r_j s_j + 2L (s_j random in S) is in K_6", np.isin(can.canon(mod2.pack(RS)), K6).all())
    rep.value("(6,6): classes r_j tau + 2L containing a norm-6 vector", int(np.isin(c66, K6).sum()))
    rep.check("(6,6): none of the 656", not np.isin(c66, K6).any())
    rep.check("consistency: no r_j tau + 2L is in K_8 (it is an odd class)", not np.isin(c66, K8).any())

    # Type (8,8).
    hits, ctrl, total = 0, 0, 0
    step = 1 << 14
    for k, u in enumerate(U):
        XU = mm(X, u)
        for i in range(0, len(XU), step):
            B = XU[i:i + step]
            f = can.canon(mod2.pack(mm(B, t)))
            hits += int(np.isin(f, K8).sum())
            if i == 0:                                       # positive control on one block per k
                ctrl += int(np.isin(can.canon(mod2.pack(B)), K8).all())
            total += len(B)
        rep.log(f"u_{k}: done ({total} pairs so far, {hits} hits)")
    rep.check("positive control: x_i u_k + 2L is in K_8 (first block for each k)", ctrl == len(U))
    rep.value("(8,8): pairs tested", total)
    rep.value("(8,8): classes x_i u_k tau + 2L containing a norm-8 vector", hits)
    rep.check("(8,8): none of the 1527984 pairs", total == 1527984 and hits == 0)
    rep.finish()


if __name__ == "__main__":
    main()
