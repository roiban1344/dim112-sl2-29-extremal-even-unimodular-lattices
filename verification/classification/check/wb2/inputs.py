# Identify the inputs of construction/W_b2: (1) base-S generates a group isomorphic to SL(2,29) containing -1;
# (2) the commutant of base-S in M_56(Q) has dimension 4 and is spanned by base-order (so B0 (x) Q is Q-irreducible
# with End = the quaternion algebra of base-order, i.e. chi_V = 2 chi with chi rational of degree 28; see notes).
# Run with SageMath:  sage -python check/wb2/inputs.py
import hashlib
from pathlib import Path
from sage.all import matrix, ZZ, QQ, libgap, block_matrix, identity_matrix

import sys
if not __debug__:
    sys.exit("assertions are needed: run without -O")
D = Path(__file__).resolve().parents[2] / 'construction/W_b2'
def mats(p, n=56):
    v = [int(t) for l in open(p) if not l.startswith('#') for t in l.split()]
    return [matrix(ZZ, n, n, v[k*n*n:(k+1)*n*n]) for k in range(len(v)//(n*n))]
for f in ('base-S.txt', 'base-order.txt', 'base-gram.txt'):
    print(f, hashlib.sha256((D/f).read_bytes()).hexdigest())
S = mats(D/'base-S.txt'); O = mats(D/'base-order.txt'); b = mats(D/'base-gram.txt')[0]
print('generators:', len(S), ' order basis:', len(O))
assert all(g*b*g.T == b for g in S)
G = libgap.Group([libgap.eval(str([[int(x) % 3 for x in r] for r in g.rows()]) + '*Z(3)^0') for g in S])
orb = libgap.Orbit(G, libgap.eval(str([int(x) % 3 for x in S[0].rows()[0]]) + '*Z(3)^0'), libgap.OnRight)
P = libgap.Image(libgap.ActionHomomorphism(G, orb, libgap.OnRight))
print('|S| =', G.Size(), ' faithful on orbit:', P.Size() == G.Size(), ' -1 in S:', libgap.eval('x -> -One(x) in x')(G),
      ' iso SL(2,29):', libgap.eval('x -> IsomorphismGroups(x, SL(2,29)) <> fail')(P))
# commutant: X g = g X for both generators
n = 56
rows = []
for g in S:
    # vec(Xg - gX) = (g^T (x) I - I (x) g) vec(X) in row-major: (X g)_{ij} = sum_k X_ik g_kj ; (g X)_{ij} = sum_k g_ik X_kj
    A = matrix(QQ, n*n, n*n, sparse=True)
    for i in range(n):
        for j in range(n):
            r = i*n + j
            for k in range(n):
                if g[k, j]: A[r, i*n + k] += g[k, j]
                if g[i, k]: A[r, k*n + j] -= g[i, k]
    rows.append(A)
K = block_matrix(QQ, [[rows[0]], [rows[1]]], sparse=True).right_kernel()
print('dim commutant over Q:', K.dimension())
span = matrix(QQ, [o.list() for o in O])
print('base-order spans the commutant:', span.rank() == 4 and all(K.basis_matrix().rank() == 4 and v in span.row_space() for v in K.basis()))
print('base-order commutes with S:', all(o*g == g*o for o in O for g in S))
