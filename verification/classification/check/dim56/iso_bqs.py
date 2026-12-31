"""An explicit isometry from B^(4)_{56,1} of Batut, Quebbemann and Scharlau (data/BQS.json) to L_56,2(M) (data/M.json).

First run python3 gen.py BQS --save, which leaves the vectors of norm 6 of BQS in build/BQS.vectors.npz.
All vectors of norm 6 of M are collected with the values N(u) of the orbits of the group. For u1 in BQS and w1 in M with
the same value of N, the vectors of V(u1) and V(w1) are coloured from their inner products (refined three times), which
every isometry with u1 -> w1 preserves. The images of 55 independent vectors of V(u1) are searched depth first among the
vectors with the same colour and the right inner products. The result F is checked in integers (F G_M F^t = G_BQS,
det F = +-1) and written to results/iso_BQS_M.json.

Usage: python3 iso_bqs.py   (about 5 minutes, about 9 GB of memory)"""
import hashlib, json, os, sys, time
from collections import Counter
import numpy as np, cypari2
from common import *
pari = cypari2.Pari(); pari.allocatemem(2 * 10 ** 9)
CH = 1_000_000
def dots(X, w):
    w = w.astype(np.float32); out = np.empty(len(X), dtype=np.float32)
    for s in range(0, len(X), CH): out[s:s + CH] = X[s:s + CH].astype(np.float32) @ w
    return out
def Nhash(X, Gr, r):
    V = X[dots(X, Gr @ r) == 3].astype(np.float32); GrF = Gr.astype(np.float32)
    IP = np.rint(V @ GrF @ V.T).astype(np.int64)
    H = np.stack([np.bincount(IP[i] + 6, minlength=13) for i in range(len(V))]); H = H[np.lexsort(H.T[::-1])]
    return hashlib.sha256(H.astype(np.int32).tobytes()).hexdigest()[:16], len(V)
t0 = time.time()
# ---- M: the orbits of the group and their values N ----
G0, gens0 = json.load(open(os.path.join(DATA, 'M.json'))); G0 = np.array(G0, dtype=np.int64)
U = bkz(G0, 24); Ui = unimodular_inverse(pari, U); Gr = U @ G0 @ U.T
gens = [U @ np.array(g, dtype=np.int64) @ Ui for g in gens0]
for g in gens: require((g @ Gr @ g.T == Gr).all(), "generator")
X = np.zeros((TOTAL, n), dtype=np.int8); cnt = 0; known = set(); reps = []
def add_orbit(x):
    global cnt
    k = x.astype(np.int16).tobytes()
    if k in known: return
    known.add(k); fr = [x]; orb = [x]
    while fr:
        F = np.array(fr); fr = []
        for g in gens:
            for y in F @ g:
                kk = y.astype(np.int16).tobytes()
                if kk not in known: known.add(kk); fr.append(y); orb.append(y)
    A = np.array(orb); require(np.abs(A).max() < 127, "int8"); require(cnt + len(A) <= TOTAL, "too many")
    X[cnt:cnt + len(A)] = A; reps.append(cnt); cnt += len(A)
for i in range(n):
    if Gr[i, i] == 6:
        e = np.zeros(n, dtype=np.int64); e[i] = 1; add_orbit(e)
p = 0
while cnt < TOTAL:
    require(p < len(reps), "closure of M stopped")
    r = X[reps[p]].astype(np.int64); p += 1
    for j in np.nonzero(dots(X[:cnt], Gr @ r) == 3)[0]:
        add_orbit(r - X[j].astype(np.int64))
        if cnt >= TOTAL: break
del known
hsM = [Nhash(X, Gr, X[ri].astype(np.int64))[0] for ri in reps]
print(f"M: {cnt} vectors, {len(reps)} orbits, {len(set(hsM))} values, t={time.time() - t0:.0f}s", flush=True)
reps = np.array(reps)
# ---- BQS: the vectors kept by gen.py ----
z = np.load(os.path.join(HERE, 'build', 'BQS.vectors.npz')); XA = z['X']; UA = z['U']; GA = z['Gr']
require(len(XA) == TOTAL, "BQS vectors")
u1 = XA[0].astype(np.int64); h1, m1 = Nhash(XA, GA, u1); require(m1 == 3728, "|V|")
require(h1 in hsM, "N(u1) of BQS is not a value of M: not isometric")
VA = XA[dots(XA, GA @ u1) == 3].astype(np.int64)
w1i = reps[hsM.index(h1)]; w1 = X[w1i].astype(np.int64)
VB = X[np.nonzero(dots(X, Gr @ w1) == 3)[0]].astype(np.int64)
require(len(VA) == len(VB) == 3728, "|V|")
IPA = VA @ GA @ VA.T; IPB = VB @ Gr @ VB.T
# colour V(u1) and V(w1) from the table of inner products (three rounds of Weisfeiler-Leman refinement)
def colours(IP):
    c = [hashlib.sha256(np.bincount(IP[i] + 6, minlength=13).astype(np.int32).tobytes()).hexdigest()[:16] for i in range(len(IP))]
    for _ in range(3):
        c2 = []
        for i in range(len(IP)):
            items = sorted(zip(IP[i].tolist(), c)); c2.append(hashlib.sha256((c[i] + repr(items)).encode()).hexdigest()[:16])
        c = c2
    return c
cA = colours(IPA); cB = colours(IPB)
require(sorted(cA) == sorted(cB), "colour multisets differ: not isometric with u1 -> w1")
# 56 independent vectors: u1, then vectors of rare colours first
cnt_c = Counter(cA); order = sorted(range(len(VA)), key=lambda j: (cnt_c[cA[j]], j))
chosen = [u1]; chi = [None]
for j in order:
    Mx = np.array(chosen + [VA[j]], dtype=float)
    if np.linalg.matrix_rank(Mx) == len(chosen) + 1: chosen.append(VA[j]); chi.append(j)
    if len(chosen) == n: break
require(len(chosen) == n, "rank of V(u1)")
CA = np.array(chosen); IA = CA @ GA @ CA.T
byc = {}
for j, c in enumerate(cB): byc.setdefault(c, []).append(j)
cand = [None] + [byc[cA[chi[i]]] for i in range(1, n)]
IB = IPB
print("colour classes", len(set(cA)), "candidate sizes", [len(c) for c in cand[1:]], flush=True)
sol = None; nodes = 0
def dfs(i, img):
    global sol, nodes
    nodes += 1
    if i == n:
        CB = np.array([w1] + [VB[j] for j in img])
        P = pari.matrix(n, n, [int(x) for x in CA.flatten()]); Q = pari.matrix(n, n, [int(x) for x in CB.flatten()])
        T = P ** -1 * Q
        if pari.denominator(T) != 1: return False
        T = np.array([[int(T[r, c]) for c in range(n)] for r in range(n)], dtype=np.int64)
        if (T @ Gr @ T.T == GA).all(): sol = T; return True
        return False
    for j in cand[i]:
        if j not in img and all(IB[j, img[k - 1]] == IA[i, k] for k in range(1, i)):
            if dfs(i + 1, img + [j]): return True
    return False
sys.setrecursionlimit(1000); dfs(1, [])
print(f"search nodes {nodes}, found {sol is not None}, t={time.time() - t0:.0f}s", flush=True)
require(sol is not None, "no isometry found")
GAo = np.array(json.load(open(os.path.join(DATA, 'BQS.json')))[0], dtype=object)
UAi = unimodular_inverse(pari, UA)
F = np.array(UAi, dtype=object) @ np.array(sol, dtype=object) @ np.array(U, dtype=object)
P = lambda A: pari.matrix(n, n, [int(x) for x in np.asarray(A).flatten()])
require(P(F) * P(G0) * pari.mattranspose(P(F)) == P(GAo) and abs(int(pari.matdet(P(F)))) == 1, "F is an isometry")
json.dump({"from": "BQS", "to": "M", "F": [[int(x) for x in r] for r in F],
           "note": "row convention: x in BQS coordinates maps to x F in M coordinates; F G_M F^t = G_BQS"},
          open(os.path.join(RES, 'iso_BQS_M.json'), 'w'))
print("PASS iso_bqs: B^(4)_{56,1} of Batut-Quebbemann-Scharlau is isometric to L_56,2(M) (explicit F)")
