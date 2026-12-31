"""Computed inputs of Section 3 and of Lemma 4.1 (rows O01-O06 and A01), from distributed files only.

usage: python3 check/modules/module_facts.py      (from verification/classification; about 3 minutes, 1 core; python3 with Sage and GAP, numpy, fpylll)

Input: S-lattices B_0 of the components, each with a Gram matrix and two generators of S:
  W_a  ../L112.01/construction/L56_{gram,generators}.txt      W_b  construction/W_b2/base-{gram,S}.txt
  R_28, P_56, P_112   check/modules/data/*.txt.gz (cut out of permutation modules by components.py)
Checked first: rank, invariance of the form, and that the generators satisfy the relations of a common pair (s1, s2) of
SL_2(29) (words in the given generators, found by GAP), so that modules can be compared element by element.

(1) O01, O02: composition factors of B_0/pB_0 for p = 2, 3, 5, 7, 29 (Brauer-Nesbitt: the same for every S-lattice), and
    which factors of different components are isomorphic (GAP MeatAxe): only W_a, W_b at 3 (O02) and W_b, R_28 at 2 (O03).
(2) A01 and the use of the image of the group ring: dimension of the image of F_p S in End(B_0/pB_0). The lattice of
    type W_a used here is L_{56,2}(M~); `genus.py local` of the L112.01 programs does the same for L_{56,2}(M).
(3) R_28 and P_56 at 29: the normalised forms, B_0^#/B_0, and the image on B_0/29 and on B_0'/29, B_0' = 29 B_0^#.
(4) O03-O05: the lattices U_r, L_X, L_{X5,X17} are built from B_0 and its dual; each is even unimodular, S-stable, and a
    vector of norm at most 8 (norm 4 for U_r) is found and verified.
(5) O06: P_112 at 29: factors, maximal submodules of B_0 and of 29 B_0^#, determinants, and the sixteen valuations.
"""
import gzip, itertools, random, re, sys, time
from pathlib import Path
from fpylll import BKZ, IntegerMatrix
import numpy as np
from sage.all import GF, QQ, ZZ, block_diagonal_matrix, block_matrix, cyclotomic_polynomial, identity_matrix, libgap, matrix

if not __debug__:
    sys.exit("assertions are needed: run without -O")

ROOT = Path(__file__).resolve().parents[2] if len(sys.argv) < 2 else Path(sys.argv[1])
DATA = Path(__file__).resolve().parent / "data"
t0 = time.time(); random.seed(1)
MTX = lambda f: libgap.eval("MTX." + f)


def say(*a):
    print(*a, f"  [{time.time() - t0:.0f} s]", flush=True)


def rows(f):
    return [[int(t) for t in l.split()] for l in (gzip.open(f, "rt") if f.suffix == ".gz" else open(f)) if l.strip() and l[0] != "#"]


def ev(w, gens, one):
    m = one
    for k in w:
        m = m * gens[k]
    return m


sl = lambda t: libgap(matrix(GF(29), 2, 2, list(t)))
hdr = {gzip.open(DATA / f"{x}.txt.gz", "rt").readline() for x in ("R28", "P56", "P112")}
STD = {re.search(r"equal to (\[.*?\]) in SL", h).group(1) for h in hdr}; assert len(STD) == 1
STD = eval(STD.pop()); SL = libgap.SL(2, 29)
comp = {}
C = ROOT / "../L112.01/construction"; W = ROOT / "construction/W_b2"
for name, fg, fs in (("Wa", C / "L56_gram.txt", C / "L56_generators.txt"), ("Wb", W / "base-gram.txt", W / "base-S.txt")):
    G = matrix(ZZ, rows(fg)); r = rows(fs); g = [matrix(ZZ, r[56 * k:56 * k + 56]) for k in range(2)]
    H = libgap.Group([libgap(x.change_ring(GF(31))) for x in g]); assert int(H.Size()) == 24360   # injective mod 31
    iso = libgap.IsomorphismGroups(H, SL); F = libgap.FreeGroup(2)
    hom = libgap.GroupHomomorphismByImagesNC(F, H, F.GeneratorsOfGroup(), H.GeneratorsOfGroup())
    gi = [x.inverse().change_ring(ZZ) for x in g]; s = []
    for t in STD:
        w = libgap.LetterRepAssocWord(libgap.PreImagesRepresentative(hom, libgap.PreImagesRepresentative(iso, sl(t)))).sage()
        m = identity_matrix(ZZ, 56)
        for a in w:
            m = m * (g[a - 1] if a > 0 else gi[-a - 1])
        s.append(m)
    comp[name] = (G, s)
for name, d in (("R28", 28), ("P56", 56), ("P112", 112)):
    r = rows(DATA / f"{name}.txt.gz"); comp[name] = (matrix(ZZ, r[:d]), [matrix(ZZ, r[d * k:d * k + d]) for k in (1, 2)])
rel = libgap.IsomorphismFpGroupByGenerators(SL, [sl(t) for t in STD]).Image().RelatorsOfFpGroup()
for name, (G, s) in comp.items():
    I = identity_matrix(ZZ, G.nrows()); si = [x.inverse().change_ring(ZZ) for x in s]
    assert G.is_symmetric() and G.is_positive_definite() and all(x * G * x.transpose() == G for x in s)
    for w in rel:
        m = I
        for a in libgap.LetterRepAssocWord(w).sage():
            m = m * (s[a - 1] if a > 0 else si[-a - 1])
        assert m == I
say(f"(0) W_a, W_b, R_28, P_56, P_112: forms positive definite and invariant; the pairs satisfy the {len(rel)} relators of (s1, s2)")


def module(ms, p):
    return libgap.GModuleByMats(libgap([[[GF(p)(x) for x in r] for r in m.rows()] for m in ms]), libgap.GF(p))


dim = lambda M: int(MTX("Dimension")(M))
iso = lambda A, B: MTX("IsomorphismModules")(A, B) != libgap.eval("fail")
factors = lambda M: sorted([(c[0], int(c[1])) for c in MTX("CollectedFactors")(M)], key=lambda c: dim(c[0]))


def image_dim(gens_list, p, target):
    """rank of the span of a random walk in S, restricted to random coordinates: a lower bound for the dimension of the
    image of F_p S, which lies in an algebra of dimension target"""
    gl = [[np.array([[int(t) for t in r] for r in m.rows()], dtype=np.float64) for m in ms] for ms in gens_list]; pool = []
    for _ in range(12):
        x = [np.eye(len(ms[0])) for ms in gl]
        for _ in range(60):
            k = random.randrange(2); x = [a @ ms[k] % p for a, ms in zip(x, gl)]
        pool.append(x)
    size = sum(a.size for a in pool[0]); pos = np.array(sorted(random.sample(range(size), min(size, 2 * target))))
    x = pool[0]; vs = []
    for _ in range(target + target // 2):
        x = [a @ b % p for a, b in zip(x, random.choice(pool))]
        vs.append(np.concatenate([a.ravel() for a in x])[pos])
    r = matrix(GF(p), np.array(vs, dtype=np.int64)).rank()
    assert r == target, (r, target)
    return r


red = lambda ms, p: [m.change_ring(GF(p)) for m in ms]
# ---- (1)
fac = {}
for p in (2, 3, 5, 7, 29):
    for name in ("Wa", "Wb", "P56", "R28"):
        fac[name, p] = factors(module(comp[name][1], p))
    say(f"(1) p = {p}: " + "; ".join(f"{x}: " + " ".join(f"{dim(c)}^{m}" for c, m in fac[x, p]) for x in ("Wa", "Wb", "P56", "R28")))
    com = [(a, b, dim(c)) for a, b in itertools.combinations(("Wa", "Wb", "P56", "R28"), 2)
           for c, _ in fac[a, p] for d, _ in fac[b, p] if dim(c) == dim(d) and iso(c, d)]
    print("    isomorphic factors of different components:", com or "none")
    assert com == {3: [("Wa", "Wb", 28)], 2: [("Wb", "R28", 28)]}.get(p, [])     # no common factor for the four types of O01
c, m = fac["Wa", 3][0]; e = int(MTX("DegreeSplittingField")(c))
say(f"    p = 3: the common factor of W_a and W_b has endomorphism field F_{3 ** e}"); assert (e, m) == (2, 2)
# ---- (2)
for name, target in (("Wa", 392), ("R28", 784), ("P56", 1568)):
    for p in (2, 3, 5, 7) + ((29,) if name == "Wa" else ()):
        image_dim([red(comp[name][1], p)], p, target)
    say(f"(2) {name}: image of F_p S in End(B_0/p) has dimension {target} for p = 2, 3, 5, 7" + (", 29" if name == "Wa" else ""))


# ---- (3)
def basis_action(B, ms):
    Bi = B.change_ring(QQ).inverse()
    return [(B * x * Bi).change_ring(ZZ) for x in ms]


def disc_module(b, ms):         # 29 b^-1: B' = 29 B^# in the coordinates of B; B'/29B = B^#/B
    P = 29 * b.inverse(); assert P.denominator() == 1; P = P.change_ring(ZZ)
    F = GF(29); Y = P.change_ring(F).row_space().basis_matrix()
    return P, module([Y.solve_left(Y * x.change_ring(F)) for x in ms], 29)


G, s = comp["R28"]; b28 = G / 15; s28 = s; assert b28.denominator() == 1; b28 = b28.change_ring(ZZ)
G, s = comp["P56"]; s56 = s; I56 = identity_matrix(ZZ, 56)
while True:                     # sqrt5 on P_56 from the class sum of an element of order 5: 29 (1 +- sqrt5)/2
    x = ev([random.randrange(2) for _ in range(20)], s, I56)
    if x != I56 and x ** 5 == I56:
        break
key = lambda y: tuple(y.change_ring(GF(31)).list()); cl = {key(x): x}; todo = [x]; si = [y.inverse().change_ring(ZZ) for y in s]
while todo:
    x = todo.pop()
    for a, c in zip(s, si):
        y = c * x * a
        if key(y) not in cl:
            cl[key(y)] = y; todo.append(y)
r5 = (2 * sum(cl.values(), 0 * I56) - 29 * I56) / 29; assert r5.denominator() == 1 and r5 ** 2 == 5 * I56 and len(cl) == 812
r5 = r5.change_ring(ZZ); phi = (I56 + r5) / 2; b56 = (3 * (phi + 2)).inverse() * G; assert b56.denominator() == 1 and b56 == b56.transpose()
b56 = b56.change_ring(ZZ); assert b56.is_positive_definite()
even = lambda M: all(M[i, i] % 2 == 0 for i in range(M.nrows()))
DUAL = {}
for name, b, ms, dt, dd, target in (("R28", b28, s28, 29 ** 9, [9], 613), ("P56", b56, s56, 29 ** 22, [5, 17], 1266)):
    assert b.det() == dt and even(b)
    P, Q = disc_module(b, ms); DUAL[name] = P
    assert [dim(c) for c, _ in factors(Q)] == dd and dim(Q) == sum(dd)
    A = red(ms, 29); A1 = red(basis_action(P, ms), 29)
    image_dim([A], 29, target); image_dim([A1], 29, target)
    say(f"(3) {name}: normalised form even, det {b.det().factor()}, B_0^#/B_0 has factors {dd}; image of F_29 S on B_0/29: {target}, on B_0'/29: {target}")


# ---- (4)
def glue(b, P, mult):
    """The lattice B_0^m + {(v X_1, ..., v X_m) : v in B_0^#, X in rows of mult}; mult: matrices commuting with S, given
    on B_0.  Returns basis (rows, rational coordinates of B_0^m) and Gram matrix."""
    d = b.nrows(); m = len(mult[0])
    top = matrix(ZZ, 29 * identity_matrix(ZZ, m * d))
    gl = block_matrix(ZZ, [[P * X for X in r] for r in mult], subdivide=False)
    B = top.stack(gl).hermite_form(include_zero_rows=False)
    return B, (B * block_diagonal_matrix([b] * m, subdivide=False) * B.transpose()) / 841


def witness(name, B, Gr, ms, m, order, poly, bound):
    """a vector of norm <= bound in the kernel of poly(g), g of the given order"""
    N = B.nrows(); assert Gr.denominator() == 1; Gr = Gr.change_ring(ZZ)
    assert Gr.det() == 1 and even(Gr)
    acts = basis_action(B, [block_diagonal_matrix([x] * m, subdivide=False) for x in ms]); I = identity_matrix(ZZ, N)
    while True:
        g = ev([random.randrange(2) for _ in range(20)], acts, I)
        if g ** order == I and all(g ** (order // q) != I for q in (2, 5, 7) if order % q == 0):
            break
    K = poly(g).left_kernel().basis_matrix(); K = (K * Gr * K.transpose()).LLL_gram().transpose() * K; k = K.nrows()
    for beta in range(10, 31, 4):       # BKZ on a scaled floating-point embedding; only the vector found is used
        A = np.linalg.cholesky((K * Gr * K.transpose()).numpy(dtype=float))
        M = IntegerMatrix.from_matrix([[int(round(t * 2 ** 24)) for t in r] for r in A.tolist()])
        BKZ.reduction(M, BKZ.Param(beta, max_loops=8))
        R = np.array([[M[i, j] for j in range(k)] for i in range(k)], dtype=float) / 2 ** 24
        U = matrix(ZZ, np.rint(np.linalg.solve(A.T, R.T).T).astype(int).tolist()); assert abs(U.det()) == 1
        K = U * K; best = min(K.rows(), key=lambda v: v * Gr * v)
        if best * Gr * best <= bound:
            break
    nv = best * Gr * best; assert 0 < nv <= bound, (name, nv)
    say(f"(4) {name}: even unimodular of rank {N}, S-stable; vector of norm {nv} in a sublattice of rank {k}")


Phi = cyclotomic_polynomial; I28 = identity_matrix(ZZ, 28); Z = 0 * I28
assert (1 + 12 ** 2) % 29 == 0
for t in (12, 17):
    B, Gr = glue(b28, DUAL["R28"], [[I28, t * I28]])
    witness(f"U_r, X = <(1,{t})>", B, Gr, s28, 2, 1, lambda g: g - 1, 4)
q = 29                          # Lagrangian planes of (F_29^4, sum x_i^2): reduced echelon bases
planes = set()
lines = [v for v in itertools.product(range(q), repeat=4) if any(v) and next(x for x in v if x) == 1 and sum(x * x for x in v) % q == 0]
F = GF(q)
def ech(u, v):
    M = matrix(F, [u, v]).echelon_form(); return tuple(int(x) for x in M.list())
for u in lines:
    if u[0] == 1:               # every plane meets x_0 != 0 or lies in x_0 = 0 (no totally isotropic plane of F^3)
        for v in lines:
            if v[0] == 0 and sum(a * b for a, b in zip(u, v)) % q == 0:
                planes.add(ech(u, v))
sp = [(p, e) for p in itertools.permutations(range(4)) for e in itertools.product((1, -1), repeat=4)]
orbs = []; left = set(planes)
while left:
    x = min(left); o = {ech([e[i] * x[p[i]] for i in range(4)], [e[i] * x[4 + p[i]] for i in range(4)]) for p, e in sp}
    orbs.append((len(o), x)); left -= o
orbs.sort(); say(f"(4) Lagrangian planes: {len(planes)}, orbits of the 384 signed permutations: {[o[0] for o in orbs]}")
assert len(planes) == 60 and [o[0] for o in orbs] == [12, 48]
for size, x in orbs:
    B, Gr = glue(b28, DUAL["R28"], [[c * I28 for c in x[:4]], [c * I28 for c in x[4:]]])
    witness(f"R_28^4, L_X, orbit of length {size}", B, Gr, s28, 4, 14, Phi(7), 8)
z = ZZ(GF(29)(12) / 11)         # z sqrt5 = 12 at one prime above 29 and -12 = 17 at the other (sqrt5 = +-11)
for lab, X, order, poly in (("(12,12)", 12 * I56, 14, Phi(7)), ("(12,17)", z * r5, 5, lambda g: g - 1)):
    B, Gr = glue(b56, DUAL["P56"], [[I56, X]])
    witness(f"P_56^2, X = {lab}", B, Gr, s56, 2, order, poly, 8)

# ---- (5)
G, s = comp["P112"]; assert G.det() == 29 ** 60
M = module(s, 29); P, Q = disc_module(G, s); M1 = module(basis_action(P, s), 29)
d0, d1, dq = ([dim(c) for c, m in factors(X) for _ in range(m)] for X in (M, M1, Q))
nm = [len(MTX("BasesMaximalSubmodules")(X)) for X in (M, M1)]
tops = sorted(112 - len(b) for b in MTX("BasesMaximalSubmodules")(M))
vals = sorted({(60 + 2 * sum(c)) % 28 for k in range(5) for c in itertools.combinations(tops, k)})
say(f"(5) P_112: det B_0 = 29^60; factors of B_0/29: {d0}, of 29B_0^# mod 29: {d1}, of B_0^#/B_0: {dq}; maximal submodules {nm}; tops {tops}")
print(f"    det(29 B_0^#) = {(P * G * P.transpose()).det().factor()}; 60 + 2 sum_I t_p mod 28 takes the values {vals}")
assert d0 == d1 == [1, 3, 7, 13, 15, 21, 25, 27] and dq == [1, 13, 21, 25] and nm == [4, 4] and tops == [3, 7, 15, 27] and 0 not in vals
assert (P * G * P.transpose()).det() == 29 ** 164
print("ALL MODULE FACTS CHECKED")
