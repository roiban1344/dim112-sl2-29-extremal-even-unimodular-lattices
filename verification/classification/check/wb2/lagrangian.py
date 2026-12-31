#!/usr/bin/env python3
"""the Lagrangian parametrisation of W_b^2 lattices, recomputed from O/29O = M_2(F_29) alone
(no MeatAxe, independent of the programs that found them), and the twelve published lattices located in it.

Inputs: construction/W_b2/base-{gram,S,order}.txt and L112.03..14-basis.txt.  Run with SageMath.
Steps (all exact):
  1. structure constants of O; matrix units e11, e12, e21, e22 of O/29O (so O/29O = M_2(F_29));
  2. Dsc = 29 B0^# / 29 B0 inside B0/29B0 (dim 48); U = Dsc e11 has dim 24, Dsc = U + U e12;
     the image of F_29 S in End(U) has dimension 576 = 24^2 (U absolutely irreducible); so Hom_S(U, Dsc) = {x -> x d : d in R},
     R = e11 (O/29) = span(e11, e12);
  3. the discriminant form: bbar(x d, x' d') = C(d, d') bbar(x e12, x') with C(d, d') = coefficient of e12 in d dbar'
     (checked on all pairs of basis vectors x, x' of U and d, d'), C alternating, non-degenerate;
  4. Lagrangian planes of (R^2, C + C) = F_29^4: 25260 = (29^2+1)(29+1);
     units O^x (12, from the norm form) act by d -> d u; group (O^x)^2 x| S_2 of order 288;
     orbits by union-find over generators, and Burnside's count over all 288 elements;
  5. for each published lattice L (29 Bz): N = B0 _|_ B0 subset L subset N^#, [L : N] = 29^48, L/N = U (x) X with
     X a Lagrangian plane; the orbit of X; the twelve orbits are pairwise distinct.
"""
import hashlib
import itertools
import math
import time
from pathlib import Path

from sage.all import ZZ, QQ, GF, matrix, vector, identity_matrix, block_diagonal_matrix

import sys
if not __debug__:
    sys.exit("assertions are needed: run without -O")

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "construction/W_b2"
p = 29
F = GF(p)
T0 = time.time()
NAMES = [("L112.03", 63), ("L112.04", 66), ("L112.05", 137), ("L112.06", 139), ("L112.07", 21), ("L112.08", 52),
         ("L112.09", 83), ("L112.10", 104), ("L112.11", 127), ("L112.12", 176), ("L112.13", 20), ("L112.14", 42)]


def say(*a):
    print(*a, f"  [{time.time() - T0:.0f} s]", flush=True)


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def ints(path):
    return [int(t) for line in open(path) if not line.lstrip().startswith("#") for t in line.split()]


def mats(path, n):
    v = ints(path)
    return [matrix(ZZ, n, n, v[k * n * n:(k + 1) * n * n]) for k in range(len(v) // (n * n))]


def algebra_dim(gens):
    one = identity_matrix(F, gens[0].nrows())
    basis = matrix(F, [one.list()]); frontier = [one]
    while frontier:
        cand = [a * g for a in frontier for g in gens]
        big = basis.stack(matrix(F, [c.list() for c in cand]))
        piv = big.pivot_rows(); k = basis.nrows()
        frontier = [cand[i - k] for i in piv if i >= k]
        basis = big.matrix_from_rows(piv)
    return basis.nrows()


INV = [0] + [pow(a, p - 2, p) for a in range(1, p)]


def rref2(r1, r2):
    """canonical reduced row echelon form of the span of two vectors of F_p^4 (python ints), as a tuple of 8."""
    r1 = list(r1); r2 = list(r2)
    j1 = next((j for j in range(4) if r1[j] % p), None)
    if j1 is None or any(r2[j] % p for j in range(4)) and next(j for j in range(4) if r2[j] % p) < j1:
        r1, r2 = r2, r1
        j1 = next(j for j in range(4) if r1[j] % p)
    c = INV[r1[j1] % p]; r1 = [(t * c) % p for t in r1]
    f = r2[j1] % p; r2 = [(a - f * b) % p for a, b in zip(r2, r1)]
    j2 = next(j for j in range(4) if r2[j])
    c = INV[r2[j2]]; r2 = [(t * c) % p for t in r2]
    f = r1[j2]; r1 = [(a - f * b) % p for a, b in zip(r1, r2)]
    return tuple(r1 + r2)


def rref_key(X):
    rows = [[int(t) for t in r] for r in X.rows()]
    return rref2(rows[0], rows[1])


def act(key, g):
    """key (8-tuple) times g (4x4 list of ints), canonicalised."""
    r1, r2 = key[:4], key[4:]
    v1 = [sum(r1[i] * g[i][j] for i in range(4)) for j in range(4)]
    v2 = [sum(r2[i] * g[i][j] for i in range(4)) for j in range(4)]
    return rref2(v1, v2)


def main():
    for f in ["base-gram.txt", "base-S.txt", "base-order.txt"] + [f"{n}-basis.txt" for n, _ in NAMES]:
        say(f"sha256 {sha(D / f)}  construction/W_b2/{f}")
    (b,) = mats(D / "base-gram.txt", 56)
    gens = mats(D / "base-S.txt", 56)
    O = mats(D / "base-order.txt", 56)
    trdZ = [QQ(a.trace()) / 28 for a in O]
    flat = matrix(QQ, [a.list() for a in O])
    # 1. structure constants
    SC = {}
    for i in range(4):
        for j in range(4):
            c = flat.solve_left(matrix(QQ, [(O[i] * O[j]).list()]))[0]
            assert c.denominator() == 1
            SC[i, j] = vector(F, c)
    mul = lambda x, y: sum((x[i] * y[j] * SC[i, j] for i in range(4) for j in range(4)), vector(F, 4))
    trd = lambda x: sum(F(trdZ[i]) * x[i] for i in range(4))
    one = vector(F, [1, 0, 0, 0])
    conj = lambda x: trd(x) * one - x
    nrd = lambda x: mul(x, conj(x))[0]  # x xbar = nrd(x) * 1
    mat56 = lambda x: sum((ZZ(int(x[i])) * O[i] for i in range(4)), matrix(ZZ, 56, 56)).change_ring(F)
    e = None
    for x1, x2, x3 in itertools.product(range(p), repeat=3):
        x0 = (1 - F(trdZ[1]) * x1 - F(trdZ[2]) * x2 - F(trdZ[3]) * x3) / F(trdZ[0])
        x = vector(F, [x0, x1, x2, x3])
        if nrd(x) == 0:
            e = x; break
    assert mul(e, e) == e and trd(e) == 1
    e22 = one - e
    basisv = [vector(F, [int(i == k) for i in range(4)]) for k in range(4)]
    e12 = next(mul(mul(e, z), e22) for z in basisv if mul(mul(e, z), e22) != 0)
    e21 = next(mul(mul(e22, z), e) for z in basisv if mul(e12, mul(mul(e22, z), e)) != 0)
    # scale e21 so that e12 e21 = e11
    lamvec = mul(e12, e21)
    s = next(lamvec[i] / e[i] for i in range(4) if e[i] != 0)
    assert lamvec == s * e
    e21 = e21 / s
    e11 = e
    assert mul(e12, e21) == e11 and mul(e21, e12) == e22 and mul(e12, e12) == 0 and mul(e21, e21) == 0
    assert conj(e11) == e22 and conj(e12) == -e12
    say(f"1. matrix units of O/29O found: e11 = {list(e11)}, e12 = {list(e12)}, e21 = {list(e21)};  e11bar = e22, e12bar = -e12")
    # 2. discriminant module
    C29 = (29 * b.inverse()).change_ring(ZZ)
    Dsc = C29.change_ring(F).row_space()
    assert Dsc.dimension() == 48
    E11, E12 = mat56(e11), mat56(e12)
    Ub = (Dsc.basis_matrix() * E11).row_space()
    UE12 = (Ub.basis_matrix() * E12).row_space()
    assert Ub.dimension() == 24 and (Ub + UE12) == Dsc and Ub.intersection(UE12).dimension() == 0
    Um = Ub.basis_matrix()
    actU = [Um.solve_left(Um * g.change_ring(F)) for g in gens]
    dU = algebra_dim(actU)
    say(f"2. Dsc = 29B0^#/29B0 has dim 48; U = Dsc e11 has dim 24, Dsc = U + U e12 (direct); image of F_29 S on U: dim {dU}")
    assert dU == 576
    # 3. form
    bZ = b

    def bbar(y, yp):  # y, yp in Dsc (vectors over F); integer lifts lie in 29 B0^#
        yl = vector(ZZ, [int(t) for t in y]); ypl = vector(ZZ, [int(t) for t in yp])
        v = yl * bZ * ypl
        assert v % 29 == 0
        return F(v // 29)

    R = [e11, e12]

    def Cform(d, dp):
        z = mul(d, conj(dp))
        # z in e11 (O/29) e22 = F e12
        sc = next(z[i] / e12[i] for i in range(4) if e12[i] != 0)
        assert z == sc * e12
        return sc
    Cm = matrix(F, 2, 2, lambda i, j: Cform(R[i], R[j]))
    # both sides are bilinear in (x, x'), so checking all pairs of basis rows of U checks the identity
    for x, xp in itertools.product(Um.rows(), repeat=2):
        w = bbar(x * E12, xp)
        for i in range(2):
            for j in range(2):
                assert bbar(x * mat56(R[i]), xp * mat56(R[j])) == Cm[i, j] * w
    say(f"3. C on R (basis e11, e12) = {Cm.rows()}; bbar(x d, x' d') = C(d,d') bbar(x e12, x') checked on all {Um.nrows()}x{Um.nrows()} pairs of basis vectors of U; "
        f"bbar(x e12, x') is not identically 0: {any(bbar(r * E12, rp) != 0 for r in Um.rows()[:3] for rp in Um.rows())}")
    assert Cm.transpose() == -Cm and Cm.det() != 0
    # 4. planes and orbits
    J = block_diagonal_matrix([Cm, Cm])
    planes = []
    for p1, p2 in itertools.combinations(range(4), 2):
        free1 = [j for j in range(p1 + 1, 4) if j != p2]; free2 = list(range(p2 + 1, 4))
        for vals in itertools.product(range(p), repeat=len(free1) + len(free2)):
            v1 = [0] * 4; v2 = [0] * 4; v1[p1] = 1; v2[p2] = 1
            for k, j in enumerate(free1):
                v1[j] = vals[k]
            for k, j in enumerate(free2):
                v2[j] = vals[len(free1) + k]
            X = matrix(F, [v1, v2])
            if (X * J * X.transpose()) == 0:
                planes.append(X)
    say(f"4. Lagrangian planes of (F^4, C+C): {len(planes)} (expected (q^2+1)(q+1) = {(p * p + 1) * (p + 1)})")
    assert len(planes) == 25260
    idx = {rref_key(X): k for k, X in enumerate(planes)}
    # units
    Nf = matrix(ZZ, 4, 4, lambda i, j: ZZ(QQ((O[i] * (QQ(O[j].trace()) / 28 * identity_matrix(QQ, 56) - O[j])).trace()) / 28))
    Uu = Nf.LLL_gram(); Nr = Uu.transpose() * Nf * Uu; Ni = Nr.inverse()
    B = [int(math.isqrt(int(2 * Ni[i, i])) + 1) for i in range(4)]
    units = []
    for c in itertools.product(*[range(-x, x + 1) for x in B]):
        cv = matrix(ZZ, [c])
        if (cv * Nr * cv.transpose())[0, 0] == 2:
            units.append(vector(F, (cv * Uu.transpose())[0]))
    assert len(units) == 12

    def right_mult(u):  # matrix of d -> d u on R (row vectors in basis e11, e12)
        rows = []
        for d in R:
            z = mul(d, u)
            Rm = matrix(F, [list(e11), list(e12)])
            rows.append(Rm.solve_left(z))
        return matrix(F, rows)
    Au = [right_mult(u) for u in units]
    for A in Au:
        assert A * Cm * A.transpose() == Cm  # units preserve C (nrd u = 1)
    Z2 = matrix(F, 2, 2, 0)
    group = []
    for i1, i2 in itertools.product(range(12), repeat=2):
        for sw in (0, 1):
            Mf = matrix(F, 4, 4, 0)
            if sw == 0:
                Mf.set_block(0, 0, Au[i1]); Mf.set_block(2, 2, Au[i2])
            else:
                Mf.set_block(0, 2, Au[i1]); Mf.set_block(2, 0, Au[i2])
            group.append(Mf)
    assert len(set(tuple(int(t) for t in g.list()) for g in group)) == 288
    for g in group:
        assert g * J * g.transpose() == J
    i_one = next(i for i, u in enumerate(units) if u == one)
    gl = [[[int(t) for t in r] for r in g.rows()] for g in group]
    gens4 = [gl[(i * 12 + i_one) * 2] for i in range(12)] + [gl[(i_one * 12 + i_one) * 2 + 1]]
    keys = [rref_key(X) for X in planes]
    assert keys == [tuple(int(t) for t in X.echelon_form().list()) for X in planes[:200]] + keys[200:]
    parent = list(range(len(planes)))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for k, key in enumerate(keys):
        for g in gens4:
            kk = idx[act(key, g)]
            ra, rb = find(k), find(kk)
            if ra != rb:
                parent[ra] = rb
    roots = {}
    for k in range(len(planes)):
        roots.setdefault(find(k), []).append(k)
    orbits = sorted(roots.values(), key=lambda o: o[0])
    sizes = sorted(set(len(o) for o in orbits))
    say(f"   orbits of the group of order 288 (union-find over 13 generators): {len(orbits)}; sizes {sizes}; total {sum(len(o) for o in orbits)}")
    fix = 0
    for g in gl:
        fix += sum(1 for key in keys if act(key, g) == key)
    say(f"   Burnside: sum_g |Fix(g)| = {fix}, / 288 = {fix / 288}")
    assert len(orbits) == 231 and fix == 231 * 288
    orbit_of = {}
    for oi, o in enumerate(orbits):
        for k in o:
            orbit_of[k] = oi
    # 5. published lattices
    bb = block_diagonal_matrix([b, b])
    seen = {}
    for name, cls in NAMES:
        (B29,) = mats(D / f"{name}-basis.txt", 112)
        Bz = B29.change_ring(QQ) / 29
        assert Bz.inverse().denominator() == 1, "N not contained in L"
        assert (Bz * bb).denominator() == 1, "L not contained in N^#"
        assert abs(Bz.det()) == QQ(29) ** -48
        Gm = Bz * bb * Bz.transpose()
        assert Gm.denominator() == 1 and all(Gm[i, i] % 2 == 0 for i in range(112)) and Gm.det() == 1
        Y = B29.change_ring(F).row_space()  # 29L / 29N inside (B0/29B0)^2
        assert Y.dimension() == 48
        Ym = Y.basis_matrix()
        K = Ym.right_kernel_matrix()  # v in Y  <=>  K v = 0
        Rm = [mat56(e11), mat56(e12)]
        rows = []
        for j in range(4):
            comp, r = divmod(j, 2)
            vs = []
            for x in Um.rows():
                v = x * Rm[r]
                full = list(v) + [0] * 56 if comp == 0 else [0] * 56 + list(v)
                vs.append(K * vector(F, full))
            rows.append(sum((list(t) for t in vs), []))
        Sys = matrix(F, rows)
        X = Sys.left_kernel().basis_matrix()
        assert X.nrows() == 2 and X * J * X.transpose() == 0
        span = []
        for c in X.rows():
            for x in Um.rows():
                span.append(list(x * (c[0] * Rm[0] + c[1] * Rm[1])) + list(x * (c[2] * Rm[0] + c[3] * Rm[1])))
        assert matrix(F, span).row_space() == Y
        oi = orbit_of[idx[rref_key(X)]]
        seen.setdefault(oi, []).append(name)
        say(f"5. {name} (declared class {cls}): N < L < N^#, [L:N] = 29^48, even unimodular; L/N = U (x) X, X Lagrangian; "
            f"orbit #{oi} of size {len(orbits[oi])}")
    assert len(seen) == 12
    say("   the twelve published lattices lie in twelve distinct orbits")
    say("all checks passed")


if __name__ == "__main__":
    main()
