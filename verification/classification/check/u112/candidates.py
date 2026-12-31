"""Section 7 (type U_112): the 92 candidates are all of them, and the local facts behind it (rows U03, U04, U07, U08).

usage: python3 check/u112/candidates.py     (from verification/classification; about 4 minutes, 1 core; python3 with Sage)

Input: only distributed files, namely lattices/L112.15/ and the 92 Gram matrices classification/U112/gram/.

1. Common coordinates.  The basis of candidate i is the Hermite normal form of a lattice in one fixed space, so for
   each i there is an upper triangular rational T_i with positive diagonal and G_i = T_i G_18 T_i^T; it is unique
   (Cholesky).  T_i is computed with 700-bit floating point, rounded to (1/4205) Z, and the identity is then checked in
   integers.  So candidate i is the lattice L_i = Z^112 T_i in V = L_18 (x) Q, with the form of L_18 = L112.15.
   Checked: every L_i is stable under the two generators of S.
2. L_m := the sum of the L_i, enlarged at (sqrt5) (where the L_i agree); O = End_S(L_m) (rank 8) and its elements of reduced norm 1 (120 of them).
3. At p5 = (sqrt5), q1, q2 = ((11 +- sqrt5)/2): the maximal S-submodules of L_m containing p L_m (GAP MeatAxe; 6, 30,
   30), the composition factors of L_m/pL_m and of L_m^#/pL_m^# (the same two), the simple quotients of both (not
   isomorphic), that the image of L_m^# in L_m/pL_m is the intersection of the maximal submodules, of codimension
   28, 4, 16, and that [L_m : L_m^#] = 5^28 * 29^20 is accounted for by these three primes.  So L_m^# is the
   intersection of all these maximal submodules (Lemma 7.3 Step 0); L_m has type M^2 and L_m^# type M'^2, with M' the only maximal
   submodule of M.  Then the dimension of the image of F_p S on the two reductions (784); at 2, 3, 7 the image on
   L_m/pL_m (1568).  The images are found from random products: these are lower bounds, equal to the upper bounds.  The class sum of an element of order 5 acts as 29(1 +- sqrt5)/2.
4. Each L_i is L_m cut with one of these maximal submodules at each of the three primes, i.e. L_i = L(x_i) with
   x_i in P^1(F_5) x P^1(F_29) x P^1(F_29).  The orbits of the 92 points under the units are pairwise disjoint and
   their sizes add up to 5400 = 6 * 30 * 30: every L(x) is S-isometric to exactly one candidate.
Needs Sage (with GAP), numpy, gmpy2.
"""
import gzip, random, sys, time
from collections import Counter
from pathlib import Path
import gmpy2
import numpy as np
from sage.all import GF, QQ, ZZ, identity_matrix, libgap, matrix, pari, vector

if not __debug__:
    sys.exit("assertions are needed: run without -O")

ROOT = Path(__file__).resolve().parents[2] if len(sys.argv) < 2 else Path(sys.argv[1])
n, DEN = 112, 5 * 29 * 29
t0 = time.time()
random.seed(1)


def say(*a):
    print(*a, f"  [{time.time() - t0:.0f} s]", flush=True)


def rows(f):
    f = ROOT / f
    return [[int(t) for t in l.split()] for l in (gzip.open(f, "rt") if f.suffix == ".gz" else open(f)) if l.strip() and l[0] != "#"]


# ---- 1. common coordinates
def upper(A):
    """U upper triangular, positive diagonal, A = U U^T (700 bits)."""
    A = np.vectorize(gmpy2.mpfr, otypes=[object])(np.array(A, dtype=object)[::-1, ::-1])
    L = np.zeros((n, n), dtype=object)
    for k in range(n):
        c = A[k:, k] / gmpy2.sqrt(A[k, k]); L[k:, k] = c
        A[k + 1:, k + 1:] -= np.outer(c[1:], c[1:])
    return L[::-1, ::-1]


def triangular(G, U0):
    """round(DEN * T) with T U0 = U, U U^T = G."""
    R = upper(G); T = np.zeros((n, n), dtype=object)
    for j in range(n):
        T[:, j] = R[:, j] / U0[j, j]; R[:, j + 1:] -= np.outer(T[:, j], U0[j, j + 1:])
    return matrix(ZZ, [[int(gmpy2.rint(DEN * x)) for x in r] for r in T])


gmpy2.get_context().precision = 700
G = matrix(ZZ, rows("lattices/L112.15/candidate-18-gram.txt"))
A = matrix(ZZ, rows("lattices/L112.15/candidate-18-isometry.txt")); Ai = A.inverse().change_ring(ZZ)
assert A * matrix(ZZ, rows("lattices/L112.15/gram.txt")) * A.transpose() == G
r = rows("lattices/L112.15/generators.txt")
g = [A * matrix(ZZ, r[k * n:(k + 1) * n]) * Ai for k in range(2)]
s5 = A * matrix(ZZ, rows("lattices/L112.15/sqrt5.txt")) * Ai
I = identity_matrix(ZZ, n)
assert all(x * G * x.transpose() == G and x * s5 == s5 * x for x in g) and s5 * s5 == 5 * I
assert G.det() == 1 and all(G[i, i] % 2 == 0 for i in range(n))
U0 = upper(G.numpy(dtype=object)); T = []
for i in range(92):
    Gi = matrix(ZZ, rows(f"classification/U112/gram/cand-{i:02d}.txt.gz"))
    Ti = triangular(Gi.numpy(dtype=object), U0)
    assert Ti * G * Ti.transpose() == DEN ** 2 * Gi, i
    T.append(Ti)
assert T[18] == DEN * I
say("1. G_i = T_i G_18 T_i^T with T_i upper triangular, 4205 T_i integral, for all 92 candidates")


def hnf(B):
    d = B.denominator()
    return (d * B).change_ring(ZZ).hermite_form(include_zero_rows=False) / QQ(d)


def inside(X, Yi):          # row lattice of X contained in that of Y = Yi^-1
    return (X * Yi).denominator() == 1


for Ti in T:
    Q = Ti.change_ring(QQ) / DEN; Qi = Q.inverse()
    assert all(inside(Q * x, Qi) for x in g)
say("   every L_i is stable under S")

# ---- 2. L_m and its endomorphism ring
Lm = I.change_ring(QQ); Li = Lm
for Ti in T:
    Q = Ti.change_ring(QQ) / DEN
    if not inside(Q, Li):
        Lm = hnf(Lm.stack(Q)); Li = Lm.inverse()
assert all(inside(Ti.change_ring(QQ) / DEN, Li) for Ti in T)
say("2. sum L' of the L_i: [L' : L_18] =", (1 / Lm.det().abs()).factor(), "(the L_i agree at p5)")
# At p5 all L_i agree with L_18, of type M M'.  L_18 has two maximal S-submodules N at p5; for the unimodular form the
# dual N^# is a minimal overlattice of L_18 of type M^2 (or M'^2: the other choice exchanges the names).
F5 = GF(5); quo = (F5 ** n).quotient(s5.change_ring(F5).row_space())
pr5 = matrix(F5, [list(quo(v)) for v in (F5 ** n).basis()]); lf5 = matrix(F5, [list(quo.lift(v)) for v in quo.basis()])
subs = libgap.eval("MTX.BasesMaximalSubmodules")(libgap.GModuleByMats(
    libgap([[list(r) for r in (lf5 * x.change_ring(F5) * pr5).rows()] for x in g]), libgap.GF(5)))
assert quo.dimension() == 56 and len(subs) == 2
sub = matrix(F5, [[F5(int(libgap.IntFFE(x))) for x in r] for r in subs[0]]) * lf5
N5 = s5.stack(sub.change_ring(ZZ)).hermite_form(include_zero_rows=False)
Lm = hnf(Lm.stack((N5 * G * N5.transpose()).inverse() * N5)); Li = Lm.inverse()
assert all(inside(Ti.change_ring(QQ) / DEN, Li) for Ti in T) and all(inside(Lm * x, Li) for x in g)
say("   L_m = L' + N^#, N a maximal S-submodule of L_18 at p5: [L_m : L_18] =", (1 / Lm.det().abs()).factor())
# coordinates of L_m from here on: S, sqrt5, the form (rational), the L_i
gm = [(Lm * x * Li).change_ring(ZZ) for x in g]; sm = (Lm * s5 * Li).change_ring(ZZ)
Gm = Lm * G * Lm.transpose()
word = lambda: [random.randrange(2) for _ in range(random.randrange(8, 24))]


def ev(w, gens, one):
    m = one
    for k in w:
        m = m * gens[k]
    return m


while True:                 # h of order 15: ker(h - 1) has rank 8 = dim_Q End_S(V), so v -> w extends to an endomorphism
    h = ev(word(), gm, I)
    if h ** 15 == I and h ** 5 != I and h ** 3 != I:
        break
K = (h - 1).left_kernel().basis_matrix(); assert K.nrows() == 8
E = matrix(GF(1000003), [K[0]]); B = [K[0]]; par = []; i = 0
while len(B) < n:
    for k in range(2):
        w = B[i] * gm[k]; E2 = E.stack(w.change_ring(E.base_ring()))
        if E2.rank() > E.rank():
            E = E2; B.append(w); par.append((i, k))
    i += 1
Mi = matrix(QQ, B[:n]).inverse(); X = []
for w in K.rows():
    R = [w]
    for i, k in par[:n - 1]:
        R.append(R[i] * gm[k])
    X.append(Mi * matrix(QQ, R))
    assert all(X[-1] * a == a * X[-1] for a in gm)
Bm = matrix(QQ, [x.list() for x in X])
O = [matrix(ZZ, n, n, list(r)) for r in (Bm.denominator() * Bm).change_ring(ZZ).saturation().rows()]
Gmi = Gm.inverse(); bar = lambda x: Gm * x.transpose() * Gmi
trd = lambda x: x.trace() / QQ(28)          # Tr_{F/Q} trd
disc = matrix(QQ, 8, 8, lambda i, j: trd(O[i] * O[j])).det()
N = matrix(QQ, 8, 8, lambda i, j: trd(O[i] * bar(O[j]))); assert N.denominator() == 1
sv = pari(N.change_ring(ZZ)).qfminim(4)     # Tr trd(x xbar) = 4 for reduced norm 1
units = []
for c in sv[2].sage().columns():
    u = sum(ci * o for ci, o in zip(c, O))
    if u * bar(u) == I:
        units += [u, -u]
say(f"   End_S(L_m): rank 8, discriminant of Tr trd = {disc} (5^4 = {5 ** 4}: maximal order), {len(units)} units of reduced norm 1")
assert abs(disc) == 5 ** 4 and len(units) == 120

# ---- 3. local structure
Ld = hnf(Gmi)               # rows: the dual of L_m in the coordinates of L_m (an S-lattice, contained in L_m)
assert Ld.denominator() == 1
Ldi = Ld.inverse()
MTX = lambda f: libgap.eval("MTX." + f)


def reduction(L, Linv, Pi, p, mats):
    """L/L Pi over F_p: projection matrix (coordinates of L -> quotient) and the action of mats."""
    F = GF(p)
    S = (L * Pi * Linv).change_ring(ZZ).change_ring(F).row_space()
    V = F ** n; Q = V.quotient(S); q = Q.dimension()
    pr = matrix(F, [list(Q(V.gen(i))) for i in range(n)])            # n x q
    lift = matrix(F, [list(Q.lift(Q.gen(i))) for i in range(q)])      # q x n
    return pr, [lift * (L * x * Linv).change_ring(ZZ).change_ring(F) * pr for x in mats]


def module(ms, p):
    return libgap.GModuleByMats(libgap([[list(r) for r in m.rows()] for m in ms]), libgap.GF(p))


def factors(M):
    return [(c[0], int(c[1]), int(MTX("Dimension")(c[0]))) for c in MTX("CollectedFactors")(M)]


def iso(A, B):
    return MTX("IsomorphismModules")(A, B) != libgap.eval("fail")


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
    return r


assert Lm.det().abs() ** -2 == Ld.det().abs() == 5 ** 28 * 29 ** 20
codim = {"p5": 28, "q1": 4, "q2": 16}
primes = {"p5": (5, sm), "q1": (29, (11 * I + sm) / 2), "q2": (29, (11 * I - sm) / 2)}
points = {}
for key, (p, Pi) in primes.items():
    Pi = Pi.change_ring(QQ)
    pr, ms = reduction(I.change_ring(QQ), I.change_ring(QQ), Pi, p, gm)
    _, md = reduction(Ld, Ldi, Pi, p, gm)
    M, Md = module(ms, p), module(md, p)
    fM, fd = factors(M), factors(Md)
    top = [libgap.eval("MTX.InducedActionFactorModule")(M, b) for b in MTX("BasesMaximalSubmodules")(M)]
    topd = [libgap.eval("MTX.InducedActionFactorModule")(Md, b) for b in MTX("BasesMaximalSubmodules")(Md)]
    assert len(fM) == 2 and all(m == 2 for _, m, _ in fM) and all(bool(MTX("IsAbsolutelyIrreducible")(c)) for c, _, _ in fM)
    assert all(iso(top[0], t) for t in top) and all(iso(topd[0], t) for t in topd) and not iso(top[0], topd[0])
    d = image_dim([ms, md], p, 784)
    subs = [matrix(GF(p), [[GF(p)(int(libgap.IntFFE(x))) for x in r] for r in b]).echelon_form() for b in MTX("BasesMaximalSubmodules")(M)]
    rad = subs[0].row_space()
    for s in subs[1:]:
        rad = rad.intersection(s.row_space())
    assert rad == (Ld.change_ring(ZZ).change_ring(GF(p)) * pr).row_space() and 56 - rad.dimension() == codim[key]
    assert len(fd) == 2 and all(any(iso(c, t) and m == k for t, k, _ in fd) for c, m, _ in fM)
    for s in subs:
        s.set_immutable()
    points[key] = (p, pr, {s: k for k, s in enumerate(subs)}, subs)
    say(f"3. {key}: L_m/pL_m has factors {sorted(x[2] for x in fM)} (each twice, absolutely irreducible, not isomorphic), "
        f"{len(subs)} maximal submodules with isomorphic quotients of dimension {int(MTX('Dimension')(top[0]))}; "
        f"the dual has {len(topd)}, with quotient of dimension {int(MTX('Dimension')(topd[0]))}, not isomorphic to it "
        f"(M^2 and M'^2); the image of the dual is the intersection of the maximal submodules, codimension {codim[key]}; "
        f"image of F_{p} S on both: {d}")
    assert d == 784 and len(subs) == len(topd) == p + 1
for p in (2, 3, 7):
    d = image_dim([[x.change_ring(GF(p)) for x in gm]], p, 1568)
    say(f"   p = {p}: image of F_{p} S on L_m/{p}L_m: {d}"); assert d == 1568

c5 = None                   # class sum of an element of order 5
while c5 is None:
    x = ev(word(), gm, I)
    if x ** 5 == I and x != I:
        c5 = x
gi = [x.inverse().change_ring(ZZ) for x in gm]; key_of = lambda x: tuple(x.change_ring(GF(31)).list())
cl = {key_of(c5): c5}; todo = [c5]
while todo:
    x = todo.pop()
    for a, b in zip(gm, gi):
        y = b * x * a; k = key_of(y)
        if k not in cl:
            cl[k] = y; todo.append(y)
S5 = sum(cl.values(), matrix(ZZ, n, n))
sign = [e for e in (1, -1) if 2 * S5 == 29 * (I + e * sm)]
say(f"   class sum of an element of order 5: {len(cl)} elements, sum = 29(1 {'+' if sign == [1] else '-'} sqrt5)/2"); assert len(cl) == 812 and sign

# ---- 4. the 92 points
unit_perm = {}
for key, (p, pr, idx, subs) in points.items():
    F = GF(p); q = pr.ncols(); lift = pr.solve_left(identity_matrix(F, q)); perms = []
    for u in units:
        uq = lift * u.change_ring(F) * pr; pm = []
        for s in subs:
            e = (s * uq).echelon_form(); e.set_immutable(); pm.append(idx[e])
        perms.append(pm)
    unit_perm[key] = perms
pts = []
for i, Ti in enumerate(T):
    C = (Ti * Li / DEN).change_ring(ZZ); x = []       # basis of L_i in the coordinates of L_m
    for key, (p, pr, idx, subs) in points.items():
        e = (C.change_ring(GF(p)) * pr).echelon_form(); e = e.matrix_from_rows(range(e.rank())); e.set_immutable(); x.append(idx[e])
    assert C.det().abs() == 5 ** 14 * 29 ** 10
    pts.append(tuple(x))
seen = {}; sizes = Counter()
for i, x in enumerate(pts):
    orb = {tuple(unit_perm[k][j][a] for k, a in zip(points, x)) for j in range(120)}
    assert not orb & seen.keys(), i
    seen.update(dict.fromkeys(orb, i)); sizes[len(orb)] += 1
say(f"4. orbits of the 92 points under the units: pairwise disjoint, sizes {dict(sizes)}, together {len(seen)} = 6*30*30 points")
assert len(seen) == 5400 and sizes == {60: 88, 30: 4}
print("THE 92 CANDIDATES ARE ALL THE LATTICES L(x)")
