"""V4. F3: L_8 is the union of the S-orbits of the 1,527,984 vectors x_i u_k, and consists of
1,517,130 regular S-orbits.

Data: x_i (i < 254,664) from certificates/norm8_reps.npz and u_k (k < 6) from
certificates/centralizer.npz. The u_k are only a convenient way to list vectors here: the
argument below uses nothing about them except that the products x_i u_k are vectors of L.

Argument (as in V3 (B))
  * every x_i u_k has norm 8;
  * the classes x_i u_k + 2L have exactly 1,517,130 distinct canonical forms;
  * for norm-8 vectors x -> x + 2L is injective up to sign (midpoint lemma, uses F1), so
    distinct canonical forms are distinct S-orbits and |S-orbit of x| = 2 |orbit of x + 2L|;
  * over the distinct canonical forms these sizes add up to 36,957,286,800 = |L_8| (V2), and all
    orbits have the full size 24,360. Hence the listed orbits are all of L_8.
The table K_8 of these canonical forms is written to out/K8.npy for V6. Its SHA-256, that of the two input files and that of the code
(this script and the modules of lib/ it uses, recorded by lib/report.py) are in
out/v4_norm8_orbits.json; V6 checks all of them before use (lib.report.load_output_of).

Also checked (not needed for F3): each u_k is an isometry of L commuting with g1, g2, and the
u_k are distinct modulo +-1.
Not checked here (not needed for the minimum of L_112, which uses only that the listed orbits cover L_8): that the x_i lie
in distinct S*-orbits (there are 254,664) and that the u_k are all of C/{+-1} (|C| = 12).
The second is checked by sage_tools/centralizer.py.

Exactness: integer arithmetic only (int64 with overflow guards, uint64 XOR).

Run time: about 9 minutes. Memory: about 2 GB.

Run:  python3 code/verify/v4_norm8_orbits.py [--data DIR] [--certificates DIR] [--out DIR]
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from lib import certs, data, exact, group, mod2, shells  # noqa: E402
from lib.report import Report  # noqa: E402

N8 = shells.N8      # |L_8| = 36957286800 from the extremal theta series (V2)


def main():
    ap = argparse.ArgumentParser(description="V4: F3 (orbits of norm-8 vectors)")
    ap.add_argument("--data", default=None)
    certs.add_arguments(ap)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    rep = Report("v4_norm8_orbits", a.out)

    G = data.gram(a.data)
    gens = data.generators(a.data)
    S = group.sl2_29_mod_sign(gens)
    X = certs.load("norm8_reps.npz", "reps", a.certificates).astype(np.int64)
    U = certs.load("centralizer.npz", "units", a.certificates).astype(np.int64)
    rep.check("254664 representatives x_i and 6 matrices u_k", X.shape == (254664, 56) and U.shape == (6, 56, 56))

    # Facts about u_k (not needed for F3).
    mm = exact.i64_matmul
    rep.check("each u_k is an isometry of L (u G u^T = G)", all((mm(mm(u, G), u.T) == G).all() for u in U))
    rep.check("each u_k commutes with g1 and g2", all((mm(u, g) == mm(g, u)).all() for u in U for g in gens))
    keys = {group.sign_normalize(u).tobytes() for u in U}
    rep.check("the u_k are distinct modulo +-1", len(keys) == 6)

    # The 1,527,984 vectors x_i u_k, in the order 6 i + k.
    Y = np.stack([mm(X, u) for u in U], axis=1).reshape(-1, 56)
    rep.check("1527984 vectors x_i u_k", len(Y) == 1527984)
    rep.check("every x_i u_k has norm 8", (exact.norms(Y, G) == 8).all())

    can = mod2.Canonical(S)
    can.self_test(S, np.random.default_rng(2))
    forms = np.empty(len(Y), dtype=np.uint64)
    sizes = np.empty(len(Y), dtype=np.int64)
    step = 1 << 15
    for i in range(0, len(Y), step):
        forms[i:i + step], sizes[i:i + step] = can.canon_and_orbit_size(mod2.pack(Y[i:i + step]))
        if (i // step) % 8 == 0:
            rep.log(f"canonical forms: {min(i + step, len(Y))} / {len(Y)}")
    K8, first = np.unique(forms, return_index=True)
    rep.value("distinct canonical forms (= distinct S-orbits)", len(K8))
    rep.check("exactly 1517130 distinct S-orbits", len(K8) == 1517130)
    vec_sizes = 2 * sizes[first]
    rep.value("orbit sizes {size: number of orbits}", {int(k): int(v) for k, v in zip(*np.unique(vec_sizes, return_counts=True))})
    rep.check("all orbits are regular (size 24360)", (vec_sizes == 24360).all())
    rep.check("sizes add up to |L_8| = 36957286800", int(vec_sizes.sum()) == N8)
    os.makedirs(rep.out_dir, exist_ok=True)
    for name, arr in (("K8.npy", K8),):
        path = os.path.join(rep.out_dir, name)
        np.save(path + ".tmp.npy", arr)
        os.replace(path + ".tmp.npy", path)
        rep.value(f"SHA-256 of out/{name}", data.sha256_file(path))
    rep.log("wrote out/K8.npy (sorted canonical forms of the norm-8 classes)")
    rep.value("SHA-256 of the inputs", certs.file_hashes(certs.K8_INPUTS, a.certificates))
    rep.finish()


if __name__ == "__main__":
    main()
