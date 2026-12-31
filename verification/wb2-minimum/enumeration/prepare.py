#!/usr/bin/env python3
"""Write the input files of enumerate.c in exact arithmetic.

  prepare.py T <T116.in> <R> <out.in>          Gram G_T and class map P of the T runs
  prepare.py N <Mprime.in> <R> <out.in>        Gram GN of M' (mode N)
  prepare.py C <Mprime.in> <out.in>            Gram GN, basis NN and form b (mode C)
  prepare.py targets <Mprime.in> <x.txt.gz> <first> <count> <out>    for each target "key r2 t..": tau = t NN^-1 and the
                                               intervals of c_i = tau_i + sum_{j>i} V_ij tau_j

G = V^T diag(D) V with V unit upper triangular is computed with fractions; every rational is written as an interval
[lo, hi] of doubles (hexadecimal, read exactly by C) that contains it, checked here in exact arithmetic.
"""
import sys, math, gzip
from fractions import Fraction as Fr

if not __debug__:
    sys.exit("assertions are needed: run without -O")

def ints(tok, k):
    return [int(next(tok)) for _ in range(k)]

def read_T(path):
    tok = iter(open(path).read().split())
    n = int(next(tok))
    G = [ints(tok, n) for _ in range(n)]
    P = [ints(tok, 8) for _ in range(n)]
    return n, G, P

def read_M(path):
    tok = iter(open(path).read().split())
    n = int(next(tok))
    G = [ints(tok, n) for _ in range(n)]
    NN = [ints(tok, n) for _ in range(n)]
    b = [ints(tok, n) for _ in range(n)]
    for i in range(n):
        for j in range(n):
            s = sum(NN[i][k] * b[k][l] * NN[j][l] for k in range(n) for l in range(n) if NN[i][k] and NN[j][l])
            assert s == G[i][j], "G != NN b NN^T"
    return n, G, NN, b

def udu(G):
    n = len(G)
    A = [[Fr(x) for x in r] for r in G]
    D = [None] * n
    V = [[Fr(0)] * n for _ in range(n)]
    for i in range(n):
        D[i] = A[i][i]
        assert D[i] > 0
        V[i][i] = Fr(1)
        for j in range(i + 1, n):
            V[i][j] = A[i][j] / D[i]
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                A[j][k] -= D[i] * V[i][j] * V[i][k]
    # check G = V^T D V exactly
    for j in range(n):
        for k in range(n):
            s = sum(D[i] * V[i][j] * V[i][k] for i in range(min(j, k) + 1))
            assert s == G[j][k]
    return D, V

def iv(q):
    f = float(q)
    lo = f if Fr(f) <= q else math.nextafter(f, -math.inf)
    hi = f if Fr(f) >= q else math.nextafter(f, math.inf)
    assert Fr(lo) <= q <= Fr(hi)
    return lo.hex() + " " + hi.hex()

def header(tag, n, R, G, D, V):
    out = [f"{tag} {n} {R}"]
    out += [" ".join(map(str, r)) for r in G]
    out += [iv(d) for d in D]
    out += [iv(V[i][j]) for i in range(n) for j in range(i + 1, n)]
    return out

def inverse(NN):
    n = len(NN)
    A = [[Fr(x) for x in NN[i]] + [Fr(int(i == j)) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        inv = 1 / A[c][c]
        A[c] = [x * inv for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [row[n:] for row in A]

def main():
    m = sys.argv[1]
    if m == "T":
        n, G, P = read_T(sys.argv[2]); R = int(sys.argv[3])
        D, V = udu(G)
        out = header("T", n, R, G, D, V) + [" ".join(map(str, r)) for r in P]
        open(sys.argv[4], "w").write("\n".join(out) + "\n")
    elif m == "N":
        n, G, NN, b = read_M(sys.argv[2]); R = int(sys.argv[3])
        D, V = udu(G)
        open(sys.argv[4], "w").write("\n".join(header("N", n, R, G, D, V)) + "\n")
    elif m == "C":
        n, G, NN, b = read_M(sys.argv[2])
        D, V = udu(G)
        out = header("C", n, 0, G, D, V) + [" ".join(map(str, r)) for r in NN] + [" ".join(map(str, r)) for r in b]
        open(sys.argv[3], "w").write("\n".join(out) + "\n")
    elif m == "targets":
        n, G, NN, b = read_M(sys.argv[2])
        D, V = udu(G)
        Ninv = inverse(NN)
        lines = []
        first, count = int(sys.argv[4]), int(sys.argv[5])
        for line in gzip.open(sys.argv[3], 'rt').read().splitlines()[first:first + count]:
            f = line.split()
            if not f:
                continue
            key, r2 = f[0], int(f[1])
            t = [int(x) for x in f[2:]]
            assert len(t) == n
            tau = [sum(t[k] * Ninv[k][i] for k in range(n) if t[k]) for i in range(n)]
            assert all(sum(tau[k] * NN[k][j] for k in range(n)) == t[j] for j in range(n)), key
            c = [tau[i] + sum(V[i][j] * tau[j] for j in range(i + 1, n)) for i in range(n)]
            lines.append(" ".join([key, str(r2)] + [iv(x) for x in c] + [str(x) for x in t]))
        open(sys.argv[6], "w").write("\n".join(lines) + "\n")
    else:
        sys.exit("unknown mode")

if __name__ == "__main__":
    main()
