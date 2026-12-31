"""Construct the S-lattices B_0 of R_28, P_56 and P_112 as sublattices of permutation modules (Sage).

usage: sage -python check/modules/components.py OUTDIR [NAME ...]      NAME in R28 P56 P112 (default: all; 2 minutes)

S = SL_2(29).  For a rational irreducible V with character sum over the Galois orbit of chi times the Schur index m,
take the subgroup H of smallest index with <1_H^S, chi> = m.  Then V occurs once in Q[H\\S]; B_0 is the saturation of the
image of the central idempotent, in an LLL-reduced basis.  Output NAME.txt.gz: the Gram matrix of the standard form of the
permutation module on B_0 and the matrices of two generators of S (row action), as integers; the comment line gives the
two generators as elements of SL_2(29).  The basis depends on choices made by GAP and by the LLL reduction, so a new run
may give another basis; module_facts.py checks the stored files and does not depend on how they were made.
"""
import gzip, sys, time
from pathlib import Path
import numpy as np
from sage.all import GF, QQ, ZZ, matrix, libgap

if not __debug__:
    sys.exit("assertions are needed: run without -O")

#         chi(1), Galois orbit, Frobenius-Schur indicator, chi(-1)/chi(1)
SPECS = {"R28": (28, 1, 1, 1), "P56": (28, 2, 1, 1), "P112": (28, 4, 1, 1)}
ONE, MINUS = (1, 0, 0, 1), (28, 0, 0, 28)
t0 = time.time()


def component(name, G, T):
    deg, olen, fs, zc = SPECS[name]
    irr = T.Irr(); ind = T.Indicator(2); o = [int(x) for x in T.OrdersClassRepresentatives()]
    iz = [c for c in (int(x) - 1 for x in T.ClassPositionsOfCentre()) if o[c] == 2][0]

    def orbit(i):
        c = irr[i]
        return sorted({int(libgap.Position(irr, libgap.GaloisCyc(c, k))) - 1 for k in libgap.PrimeResidues(libgap.Conductor(c))})
    cand = [i for i in range(len(irr)) if int(irr[i][0]) == deg and len(orbit(i)) == olen and int(ind[i]) == fs
            and int(irr[i][iz]) == zc * deg]
    assert len({tuple(orbit(i)) for i in cand}) == 1
    i0 = cand[0]; orb = orbit(i0); m = 2 if fs == -1 else 1
    rat = [int(m * sum((irr[j][k] for j in orb), libgap(0))) for k in range(len(irr))]
    best = None
    for cl in G.ConjugacyClassesSubgroups():
        H = cl.Representative(); idx = int(G.Size()) // int(H.Size())
        if idx > 4000 or (best and idx >= best[0]):
            continue
        if int(libgap.ScalarProduct(T, libgap.PermutationCharacter(G, H), irr[i0])) == m:
            best = (idx, H)
    idx, H = best
    hom = libgap.ActionHomomorphism(G, libgap.RightCosets(G, H), libgap.OnRight)
    img = lambda g: np.array([int(x) - 1 for x in libgap.ListPerm(libgap.Image(hom, g), idx)])
    # A rational character of S depends only on the trace, except at +-1 (the two classes of elements of order 29 are
    # Galois conjugate, and so are those of order 58).
    mat2 = lambda g: tuple(int(libgap.IntFFE(x)) for r in libgap.PreImagesRepresentative(ISO, g) for x in r)
    val = {}
    for k, C in enumerate(T.ConjugacyClasses()):
        M = mat2(C.Representative()); key = M if M in (ONE, MINUS) else (M[0] + M[3]) % 29
        assert val.setdefault(key, rat[k]) == rat[k]
    gens = [(mat2(g), img(g)) for g in G.GeneratorsOfGroup()]
    E = np.zeros((idx, idx), dtype=np.int64); ar = np.arange(idx)
    seen = {ONE}; todo = [(ONE, ar)]
    while todo:
        M, p = todo.pop()
        E[ar, p] += val[M if M in (ONE, MINUS) else (M[0] + M[3]) % 29]
        for N, q in gens:
            MN = ((M[0] * N[0] + M[1] * N[2]) % 29, (M[0] * N[1] + M[1] * N[3]) % 29,
                  (M[2] * N[0] + M[3] * N[2]) % 29, (M[2] * N[1] + M[3] * N[3]) % 29)
            if MN not in seen:
                seen.add(MN); todo.append((MN, q[p]))
    assert len(seen) == 24360
    Em = matrix(ZZ, E.tolist())
    assert Em.rank() == deg * olen * m
    B = Em.row_module(ZZ).basis_matrix()
    B = B.saturation()
    B = B.LLL()
    piv = B.change_ring(GF(10007)).pivots(); Binv = B.matrix_from_columns(piv).change_ring(QQ).inverse()
    acts = []
    for g in G.GeneratorsOfGroup():
        p = img(g)
        P = B.matrix_from_columns(np.argsort(p).tolist())      # B times the permutation matrix e_i -> e_p(i)
        A = P.matrix_from_columns(piv) * Binv
        assert A.denominator() == 1 and A * B == P
        acts.append(A.change_ring(ZZ))
    return B * B.transpose(), acts, idx, int(H.Size()), [M for M, _ in gens]


if __name__ == "__main__":
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    ISO = libgap.IsomorphismPermGroup(libgap.SL(2, 29)); G = libgap.Image(ISO); T = libgap.CharacterTable(G)
    for name in sys.argv[2:] or SPECS:
        G0, acts, idx, h, sl = component(name, G, T)
        for a in acts:
            assert a * G0 * a.transpose() == G0
        with gzip.GzipFile(out / f"{name}.txt.gz", "wb", mtime=0) as f:
            f.write(f"# {name}: Gram matrix of B_0, then two generators of S = SL_2(29) (row action), equal to {sl} in SL_2(29); |H| = {h}, index {idx}\n".encode())
            for M in [G0] + acts:
                f.write("".join(" ".join(map(str, r)) + "\n" for r in M.rows()).encode())
        print(f"{name}: rank {G0.nrows()}, |H| = {h}, index {idx}, {len(acts)} generators, det = {G0.det().factor()}  [{time.time() - t0:.0f} s]", flush=True)
