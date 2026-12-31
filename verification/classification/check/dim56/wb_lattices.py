"""The even unimodular lattices of dimension 56 of type W_b, from construction/W_b2/base-*.txt.

- Read B0 (Gram matrix b, det 29^48), the two generators of SL2(29) and the four basis elements of the maximal order O.
- From an idempotent e of rank 1 of O/29O form R = e(O/29O) (dimension 2), and for each of the 30 lines d of P^1(F_29)
  the lattice L_d = {x in B0^#: 29x mod 29 in D'.d}, where D' is the row space of 29 b^-1. All 30 are even unimodular.
- The 12 units of O (minimal vectors of the norm form) have orbits of lengths 6,6,6,6,3,3 on P^1.
- Write the Gram matrix and the generators of SL2(29) of the representatives (1:0),(0:1),(1:1),(5:1) (length 6) and
  (2:1),(9:1) (length 3) to data/W{s}_{t}.json.

Usage: python3 wb_lattices.py   (cypari2; 30 seconds)"""
import json, os, random, sys
import cypari2
from common import *
pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9)
T = pari.mattranspose
def M(rows): return pari.matrix(len(rows), len(rows[0]), [x for r in rows for x in r])
b = M(rd(os.path.join(WB2, 'base-gram.txt'))); Sr = rd(os.path.join(WB2, 'base-S.txt')); Or = rd(os.path.join(WB2, 'base-order.txt'))
g = [M(Sr[56 * i:56 * i + 56]) for i in range(2)]; o = [M(Or[56 * i:56 * i + 56]) for i in range(4)]
require(pari.valuation(pari.matdet(b), 29) == 48 and abs(pari.matdet(b)) == 29 ** 48, "det b")
require(all(int(b[i, i]) % 2 == 0 for i in range(56)), "b even")
for x in g: require(x * b * T(x) == b, "S preserves b")
for x in o:
    for y in g: require(x * y == y * x, "O commutes with S")
Y = 29 * b ** -1; require(pari.denominator(Y) == 1, "29 b^-1 integral")
Dm = pari(f"matimage(Mod({T(Y)},29))")
require(int(pari.matsize(Dm)[1]) == 48, "dim D' = 48")
def red(x): return pari(f"Mod({x},29)")
Om = [red(x) for x in o]
random.seed(1); e = None
for _ in range(2000):
    c = [random.randrange(29) for _ in range(4)]
    x = sum((ci * oi for ci, oi in zip(c, Om)), pari("Mod(0,29)*matid(56)"))
    fs = pari(f"factor(minpoly({x}))")[0]
    if len(fs) == 2 and pari.poldegree(fs[0]) == 1 and pari.poldegree(fs[1]) == 1:
        r1 = -pari.polcoef(fs[0], 0); r2 = -pari.polcoef(fs[1], 0)
        e = (x - r2 * pari("matid(56)")) * (r1 - r2) ** -1; break
require(e is not None and e * e == e, "idempotent e")
def vec(y): return [y[i, j] for i in range(56) for j in range(56)]
Bm = []
for x in [e * x for x in Om]:
    test = Bm + [x]
    if pari.matrank(pari.matrix(len(test), 56 * 56, [v for y in test for v in vec(y)])) == len(test): Bm.append(x)
require(len(Bm) == 2, "dim R = 2")
d1, d2 = Bm
lines = [(1, 0)] + [(t, 1) for t in range(29)]
DT = T(Dm)
def lattice(s, t):
    d = s * d1 + t * d2
    Vl = pari.lift(pari.matimage(T(DT * d)))
    Bz = T(pari.mathnf(pari.matconcat([Vl, 29 * pari.matid(56)])))
    return Bz, Bz * b * T(Bz) / (29 * 29)
for (s, t) in lines:
    Bz, Gram = lattice(s, t)
    require(pari.denominator(Gram) == 1 and all(int(Gram[i, i]) % 2 == 0 for i in range(56)) and pari.matdet(Gram) == 1,
            f"L_({s}:{t}) even unimodular")
print("30 lattices L_d (d in P^1(F_29)): all even unimodular", flush=True)
# units: the minimal vectors of the norm form of O (dimension 4) that preserve b
b00 = b[0, 0]
Q = pari.matrix(4, 4, [(o[i] * b * T(o[j]) + o[j] * b * T(o[i]))[0, 0] / b00 for i in range(4) for j in range(4)])
vs = pari(f"qfminim({Q},2,,2)[3]"); units = []
for k in range(int(pari.matsize(vs)[1])):
    x = sum((int(vs[i, k]) * o[i] for i in range(4)), 0 * o[0])
    if x * b * T(x) == b: units += [x, -x]
require(len(units) == 12, "12 units")
def line(y):
    for (s, t) in lines:
        z = s * d1 + t * d2
        for lam in range(1, 29):
            if lam * z == y: return (s, t)
    fail("line not found")
seen = {}; orbs = []
for L0 in lines:
    if L0 in seen: continue
    orb = {L0}; stack = [L0]
    while stack:
        s, t = stack.pop(); d = s * d1 + t * d2
        for u in units:
            l2 = line(d * red(u))
            if l2 not in orb: orb.add(l2); stack.append(l2)
    for l in orb: seen[l] = len(orbs)
    orbs.append(sorted(orb))
for i, ob in enumerate(orbs): print("orbit", i, len(ob), ob)
require(sorted(len(x) for x in orbs) == [3, 3, 6, 6, 6, 6], "orbit sizes 6,6,6,6,3,3")
reps = [(1, 0), (0, 1), (1, 1), (5, 1), (2, 1), (9, 1)]
require(sorted(seen[r] for r in reps) == list(range(6)), "one representative per orbit")
os.makedirs(DATA, exist_ok=True)
for (s, t) in reps:
    Bz, Gram = lattice(s, t); Bi = Bz ** -1
    gl = [Bz * x * Bi for x in g]
    for x in gl: require(pari.denominator(x) == 1 and x * Gram * T(x) == Gram, "S acts on L_d")
    tl = lambda A: [[int(A[i, j]) for j in range(56)] for i in range(56)]
    json.dump([tl(Gram), [tl(x) for x in gl]], open(os.path.join(DATA, f'W{s}_{t}.json'), 'w'))
    print(f"wrote data/W{s}_{t}.json (orbit size {len(orbs[seen[(s, t)]])})", flush=True)
print("PASS wb_lattices: 30 even unimodular lattices, unit orbits 6,6,6,6,3,3")
