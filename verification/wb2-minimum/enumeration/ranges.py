#!/usr/bin/env python3
"""Bound every integer that enumerate.c forms, for the inputs of the W_b² run.

  python3 ranges.py

At level i the program visits the integers k with a <= k <= b, where a, b are the floor and the ceiling of
-(centre) -/+ r plus/minus one, the centre is c_i + sum_{j>i} V_ij y_j and r = sqrt((R - P)/D_i) <= sqrt(R/D_i).
So |y_i| <= B_i with B_i = floor(1.001 (sum_{j>i} |V_ij| B_j + max |c_i| + sqrt(R/D_i))) + 3, by downward
induction; the factor 1.001 absorbs the widening of the intervals. From these bounds the script checks:
the conversions floor/ceil -> long long and k -> double are exact (|k| < 2^53); the class code of T
(|sum y_i P_ic| < 2^63); the coordinates x = t + y NN of C (|x| < 2^40, the bound the program enforces);
and the leaf norms in 128-bit integers (< 2^126).
"""
import sys, os, math, glob, gzip
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from prepare import read_T, read_M, udu, inverse

W = os.path.join(HERE, '../data')
ok = True
def need(c, m):
    global ok
    print(("ok  " if c else "FAIL"), m)
    ok = ok and c

def bounds(D, V, R, cmax):
    n = len(D); B = [0] * n
    for i in reversed(range(n)):
        s = sum(abs(float(V[i][j])) * B[j] for j in range(i + 1, n)) + cmax[i] + math.sqrt(R / float(D[i]))
        B[i] = math.floor(1.001 * s) + 3
    return B

def leaf_bound(M, B):
    n = len(B)
    return sum(B[i] * sum(abs(M[i][j]) * B[j] for j in range(n)) for i in range(n))

n, G, P = read_T(os.path.join(W, "T116.in")); D, V = udu(G)
B = bounds(D, V, 116, [0.0] * n)
need(max(B) < 2**53, f"T: |y_i| <= {max(B)}")
need(max(sum(B[i] * abs(P[i][c]) for i in range(n)) for c in range(8)) < 2**63, "T: class code sums")
need(leaf_bound(G, B) < 2**126, f"T: leaf norms < 2^{math.log2(leaf_bound(G, B)):.1f}")

n, G, NN, b = read_M(os.path.join(W, "Mprime.in")); D, V = udu(G)
B = bounds(D, V, 232, [0.0] * n)
need(max(B) < 2**53, f"N: |y_i| <= {max(B)}")
need(leaf_bound(G, B) < 2**126, f"N: leaf norms < 2^{math.log2(leaf_bound(G, B)):.1f}")

# C: the centres c_i = tau_i + sum_{j>i} V_ij tau_j of the targets, tau = t NN^-1 (NN^-1 exact, then rounded);
# 1.01 |.| + 1e-3 bounds |c_i|.
Ninv = [[float(x) for x in r] for r in inverse(NN)]
cmax = [0.0] * n; Rmax = 0; tmax = 0; count = {}
for f in sorted(glob.glob(os.path.join(W, "targets/*.txt.gz"))):
    for line in gzip.open(f, 'rt'):
        t = line.split()
        if not t: continue
        name = os.path.basename(f)[:-7]
        count[name] = count.get(name, 0) + 1
        Rmax = max(Rmax, int(t[1]))
        x = [int(a) for a in t[2:]]
        tau = [abs(sum(x[k] * Ninv[k][i] for k in range(n))) for i in range(n)]
        tmax = max(tmax, max(map(abs, x)))
        for i in range(n):
            c = tau[i] + sum(abs(float(V[i][j])) * tau[j] for j in range(i + 1, n))
            cmax[i] = max(cmax[i], 1.01 * c + 1e-3)
lat = {f"L112.{k:02d}" for k in range(3, 15)}
need(set(count) == lat | {"control"} and sum(count.values()) == 12426 + 496,
     f"C: the target files of the twelve lattices ({sum(count.get(k, 0) for k in lat)} targets) and the control are present")
B = bounds(D, V, Rmax, cmax)
X = [tmax + sum(abs(NN[i][k]) * B[i] for i in range(n)) for k in range(n)]
need(max(B) < 2**53, f"C: radius <= {Rmax}, |c_i| <= {max(cmax):.1f}, |y_i| <= {max(B)}")
need(max(X) < 2**40, f"C: |x_k| <= {max(X)}")
need(leaf_bound(b, X) < 2**126, f"C: leaf norms < 2^{math.log2(leaf_bound(b, X)):.1f}")
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
