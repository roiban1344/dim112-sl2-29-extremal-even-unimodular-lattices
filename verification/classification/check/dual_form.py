#!/usr/bin/env python3
"""Check Chapter 6, Prop. 6.4 on L112.15 with exact arithmetic (standard library only):
the form of the lattice is b_s(x, y) = b0(x s, y), and the self-duality condition reads X#_{b0} = X s (not X s^-1).
第 6 章 命題 6.4 を L112.15 で厳密に検査する：格子の形式は b_s(x, y) = b0(x s, y)、自己双対の条件は X# = X s。

Inputs: lattices/L112.15/{gram.txt (G, the form b_s), b0-gram.txt (G0, the form b0), sqrt5.txt (sigma = sqrt5)}.
s = 1/(174 phi sqrt5) = 1/348 - sqrt5/1740 acts by S = I/348 - sigma/1740.
  (1) G = S G0 (so b_s(x, y) = b0(x s, y) on this basis; S commutes with the action and G0 is symmetric).
  (2) X# for b0 is the row lattice of G0^-1 and X s that of S; they agree iff S G0 = G is in GL_n(Z): det G = 1.
  (3) X s^-1 (row lattice of S^-1 = 435 I + 87 sigma) would agree with X# iff S^-1 G0 is in GL_n(Z); its determinant
      is det(S^-1) det(G0) = 151380^56 * 151380^56 != +-1, so the condition with s^-1 fails.
Run / 実行:  python3 check/dual_form.py
"""
import sys
from fractions import Fraction
from pathlib import Path

D = Path(__file__).resolve().parent.parent / "lattices/L112.15"
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check import det_bareiss, matmul  # noqa: E402


def rows(p):
    return [[int(t) for t in l.split()] for l in open(p) if l.strip() and not l.startswith("#")]


G, G0, sig = rows(D / "gram.txt"), rows(D / "b0-gram.txt"), rows(D / "sqrt5.txt")
n = len(G)
ok = True
S = [[Fraction(int(i == j), 348) - Fraction(sig[i][j], 1740) for j in range(n)] for i in range(n)]
SG0 = matmul(S, G0)
c1 = all(SG0[i][j] == G[i][j] for i in range(n) for j in range(n)) and all(G0[i][j] == G0[j][i] for i in range(n) for j in range(i))
print(f"(1) G = S G0 with s = 1/348 - sqrt5/1740, G0 symmetric: {c1}")
dG, dG0 = det_bareiss(G), det_bareiss(G0)
Sinv = [[435 * int(i == j) + 87 * sig[i][j] for j in range(n)] for i in range(n)]
c_inv = all(sum(Sinv[i][k] * S[k][j] for k in range(n)) == int(i == j) for i in range(n) for j in range(n))
dSinv = det_bareiss(Sinv)
c2 = dG == 1
c3 = c_inv and abs(dSinv * dG0) != 1 and dSinv == 151380 ** 56 and dG0 == 151380 ** 56
print(f"(2) X# = X s: det G = {dG}: {c2}")
print(f"(3) X# != X s^-1: S^-1 = 435 I + 87 sigma: {c_inv}; det S^-1 = 151380^56: {dSinv == 151380 ** 56}; "
      f"det G0 = 151380^56: {dG0 == 151380 ** 56}; so det(S^-1 G0) = 151380^112 != 1: {c3}")
ok = c1 and c2 and c3
print("PROP. 6.4 DUALITY CHECKED ON L112.15" if ok else "FAILED")
sys.exit(0 if ok else 1)
