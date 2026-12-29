#!/usr/bin/env python3
"""Check the identification A ≅ L_56,2(M~), B ≅ L_56,2(M) (Python 3.11+, standard library only; seconds).
A ≅ L_56,2(M~)、B ≅ L_56,2(M) の同定を確かめる（標準ライブラリのみ、数秒）。

data/identify-A.txt and data/identify-B.txt hold T and Gnebe with T G T^T = Gnebe, det T = ±1, where G is GA or GB of
data/frame.txt and Gnebe is the Gram matrix of Nebe's lattice built from the definition [Neb98] by
code/supplementary/nebe/lattices.py of the L112a paper repository (tag v2026-10-19.1), LLL-reduced with PARI's qflllgram.
The SL_2(29)-equivariance of T and the construction of Gnebe are not re-checked here (see README §5).
data/identify-{A,B}.txt の T と Gnebe について T G T^T = Gnebe、det T = ±1 を確かめる。

Run / 実行:  python3 identify.py
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read_blocks(path):
    """Integer matrices separated by '# name' lines -> {name: list of rows} (same format as verify.py)."""
    out, name, cur = {}, "_", []
    for line in open(path):
        s = line.strip()
        if not s:
            continue
        if s.startswith("#"):
            if cur:
                out[name] = cur
                cur = []
            name = s[1:].strip()
            continue
        cur.append([int(t) for t in s.split()])
    if cur:
        out[name] = cur
    return out


def det_bareiss(M):
    A = [list(r) for r in M]
    n, sign, prev = len(A), 1, 1
    for k in range(n - 1):
        if A[k][k] == 0:
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    A[k], A[i] = A[i], A[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def mul(P, Q):
    Qt = list(zip(*Q))
    return [[sum(a * b for a, b in zip(r, c)) for c in Qt] for r in P]


def main():
    fr = read_blocks(HERE / "data" / "frame.txt")
    bad = 0
    for side, gname, nebe in (("A", "GA", "L_56,2(M~)"), ("B", "GB", "L_56,2(M)")):
        d = read_blocks(HERE / "data" / f"identify-{side}.txt")
        T, Gn, G = d["T"], d["Gnebe"], fr[gname]
        good = mul(mul(T, G), [list(r) for r in zip(*T)]) == Gn and abs(det_bareiss(T)) == 1
        print(("  [ok]   " if good else "  [FAIL] ") + f"{side} ≅ {nebe}: T {gname} T^T = Gnebe, det T = ±1")
        bad += not good
    print("PASSED" if not bad else "FAILED")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
