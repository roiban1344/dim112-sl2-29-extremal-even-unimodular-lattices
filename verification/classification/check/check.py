#!/usr/bin/env python3
"""Check every entry of the collection with exact integer arithmetic (Python 3.11+, standard library only).
コレクションのすべての項目を整数演算で検査する（Python 3.11 以上、標準ライブラリのみ）。

For each lattices/<id>/entry.toml:
各 lattices/<id>/entry.toml について:
  * the SHA-256 of every listed file matches / 列挙したファイルの SHA-256 が一致する
  * GRAM is a symmetric integer matrix of size DIMENSION, with determinant DET (Bareiss)
    GRAM は DIMENSION 次の対称な整数行列で、行列式は DET（Bareiss 法）
  * GRAM is positive definite: all leading principal minors are positive (Sylvester's criterion, exact)
    GRAM は正定値：首座小行列式がすべて正（Sylvester の判定法、厳密）
  * PROPERTIES: even (all diagonal entries even), unimodular (DET = 1)
    PROPERTIES: 偶（対角成分がすべて偶数）、ユニモジュラー（DET = 1）
  * DIVISORS is 1^n when DET = 1 / DET = 1 なら DIVISORS は 1^n
  * every listed isometry M between two Gram matrices satisfies M G_from M^T = G_to, det M = +-1
    列挙した等長写像 M は M G_from M^T = G_to、det M = ±1 を満たす
  * every matrix in GROUP_GENERATORS (or SUBGROUP_GENERATORS) is an isometry: g G g^T = G
    GROUP_GENERATORS（または SUBGROUP_GENERATORS）の各行列は等長変換: g G g^T = G
  * the vector in minimal_vector (if given) is nonzero and has norm MINIMAL_NORM: the minimum is at most that
    minimal_vector のベクトルは 0 でなくノルムが MINIMAL_NORM：最小ノルムはそれ以下
  * for an even unimodular lattice marked extremal: MINIMAL_NORM, KISSING_NUMBER, HERMITE_NUMBER and the
    stated theta coefficients agree with the extremal theta series (computed here)
    極値と記した偶ユニモジュラー格子では、MINIMAL_NORM・KISSING_NUMBER・HERMITE_NUMBER・記載したテータ係数が、
    ここで計算する極値テータ級数と一致する

What this script cannot check: the minimal norm itself (that is the hard part; see each entry's
verification section) and the group order (needs a computer algebra system; see tools/README).
このスクリプトで確かめられないもの: 最小ノルムそのもの（難しいのはここ。各項目の検証の節を見る）と群の位数（数式処理系が要る）。

Run / 実行:  python3 tools/check.py [lattices/<id> ...]
"""
import hashlib
import sys
import tomllib
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FAILED = []


def ok(cond, msg):
    print(("  [ok]   " if cond else "  [FAIL] ") + msg)
    if not cond:
        FAILED.append(msg)
    return cond


def read_matrices(path, n):
    """Integers of a text file (lines starting with '#' ignored), as a list of n x n matrices.
    テキストファイルの整数（'#' で始まる行は除く）を n × n 行列の列として。"""
    vals = [int(t) for line in open(path) if not line.startswith("#") for t in line.split()]
    assert len(vals) % (n * n) == 0, f"{path}: {len(vals)} integers is not a multiple of {n * n}"
    return [[vals[k * n * n + i * n:k * n * n + (i + 1) * n] for i in range(n)] for k in range(len(vals) // (n * n))]


def det_bareiss(A):
    """Exact determinant of an integer matrix (fraction-free Gaussian elimination).
    整数行列の厳密な行列式（分数を使わない消去）。"""
    M = [row[:] for row in A]
    n, sign, prev = len(M), 1, 1
    for k in range(n - 1):
        if M[k][k] == 0:
            p = next((i for i in range(k + 1, n) if M[i][k] != 0), None)
            if p is None:
                return 0
            M[k], M[p] = M[p], M[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]


def leading_minors(A):
    """The leading principal minors d_1, ..., d_n of an integer matrix, exactly (Bareiss elimination without pivoting:
    after step k the pivot is d_(k+1)). Stops at the first minor that is <= 0.
    整数行列の首座小行列式 d_1, ..., d_n（ピボット交換なしの Bareiss 消去。第 k 段のピボットが d_(k+1)）。
    最初に 0 以下になった所で止める。"""
    M = [row[:] for row in A]
    n, prev, minors = len(M), 1, []
    for k in range(n):
        minors.append(M[k][k])
        if M[k][k] <= 0:
            break
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return minors


def matmul(A, B):
    Bt = list(zip(*B))
    return [[sum(a * b for a, b in zip(row, col)) for col in Bt] for row in A]


def extremal_theta(n, prec):
    """Coefficients a_0, a_1, ... (a_m = number of vectors of norm 2m) of the extremal theta series of an
    even unimodular lattice of rank n (8 | n): the unique modular form of weight n/2 with a_1 = ... = a_mu = 0.
    階数 n の偶ユニモジュラー格子の極値テータ級数の係数（a_m はノルム 2m のベクトルの本数）。"""
    def sigma3(m):
        return sum(d ** 3 for d in range(1, m + 1) if m % d == 0)

    def mul(a, b):
        c = [0] * prec
        for i, x in enumerate(a):
            if x:
                for j in range(prec - i):
                    c[i + j] += x * b[j]
        return c

    def power(a, e):
        r = [1] + [0] * (prec - 1)
        for _ in range(e):
            r = mul(r, a)
        return r
    E4 = [1] + [240 * sigma3(m) for m in range(1, prec)]
    p = [1] + [0] * (prec - 1)
    for m in range(1, prec):
        for _ in range(24):
            for i in range(prec - 1, m - 1, -1):
                p[i] -= p[i - m]
    D = [0] + p[:prec - 1]
    k, mu = n // 2, n // 24
    basis = [mul(power(E4, (k - 12 * j) // 4), power(D, j)) for j in range(mu + 1)]
    f = [Fraction(x) for x in basis[0]]
    for j in range(1, mu + 1):
        c = f[j]
        f = [x - c * y for x, y in zip(f, basis[j])]
    assert all(x.denominator == 1 for x in f)
    return [int(x) for x in f]


def check_entry(d):
    e = tomllib.load(open(d / "entry.toml", "rb"))
    c, col = e["catalogue"], e["collection"]
    print(f"{d.name}: {c['NAME']}")
    for name, h in col.get("sha256", {}).items():
        ok(hashlib.sha256((d / name).read_bytes()).hexdigest() == h, f"SHA-256 of {name}")
    n = c["DIMENSION"]
    G = read_matrices(d / c["GRAM"], n)
    ok(len(G) == 1, f"GRAM holds one {n} x {n} matrix")
    G = G[0]
    ok(all(G[i][j] == G[j][i] for i in range(n) for j in range(i)), "GRAM is symmetric")
    det = det_bareiss(G)
    ok(det == c["DET"], f"det GRAM = {det} (DET = {c['DET']})")
    minors = leading_minors(G)
    ok(len(minors) == n and all(m > 0 for m in minors), "GRAM is positive definite (all leading principal minors > 0)")
    props = c.get("PROPERTIES", {})
    if "even" in props:
        ok(all(G[i][i] % 2 == 0 for i in range(n)) == props["even"], f"even = {props['even']}")
    if "unimodular" in props:
        ok((det == 1) == props["unimodular"], f"unimodular = {props['unimodular']}")
    if det == 1:
        ok(c["DIVISORS"] == f"1^{n}", f"DIVISORS = {c['DIVISORS']}")
    for key in ("GROUP_GENERATORS", "SUBGROUP_GENERATORS"):
        if key in c:
            gens = read_matrices(d / c[key], n)
            good = all(matmul(matmul(g, G), [list(r) for r in zip(*g)]) == G for g in gens)
            ok(good, f"{key}: {len(gens)} matrices, all with g G g^T = G")
    for iso in col.get("isometries", []):
        M = read_matrices(d / iso["file"], n)[0]
        Gf, Gt = read_matrices(d / iso["from"], n)[0], read_matrices(d / iso["to"], n)[0]
        ok(matmul(matmul(M, Gf), [list(r) for r in zip(*M)]) == Gt and abs(det_bareiss(M)) == 1,
           f"isometry {iso['file']}: M G({iso['from']}) M^T = G({iso['to']}), det M = +-1")
    if "minimal_vector" in col:
        w = [int(t) for line in open(d / col["minimal_vector"]) if not line.startswith("#") for t in line.split()]
        nw = sum(w[i] * G[i][j] * w[j] for i in range(n) if w[i] for j in range(n) if w[j])
        ok(len(w) == n and any(w) and nw == c["MINIMAL_NORM"],
           f"minimal_vector {col['minimal_vector']}: a nonzero vector of norm {nw} = MINIMAL_NORM (so the minimum is at most {nw})")
    if props.get("extremal") and props.get("even") and det == 1:
        mu = n // 24
        theta = extremal_theta(n, mu + 4)
        ok(c["MINIMAL_NORM"] == 2 * mu + 2, f"declared MINIMAL_NORM = {c['MINIMAL_NORM']} equals the extremal bound 2[n/24]+2 = {2 * mu + 2} (declared value; the minimum is not computed here)")
        ok(c["KISSING_NUMBER"] == theta[mu + 1], f"declared KISSING_NUMBER = {c['KISSING_NUMBER']} agrees with the extremal theta series ({theta[mu + 1]})")
        ok(c["HERMITE_NUMBER"] == c["MINIMAL_NORM"], "HERMITE_NUMBER = MINIMAL_NORM / DET^(1/n) = MINIMAL_NORM")
        for k, v in col.get("theta_series", {}).items():
            m = int(k.removeprefix("norm_")) // 2
            ok(theta[m] == v if m < len(theta) else False, f"declared theta coefficient: norm {2 * m}: {v} agrees with the extremal theta series")


def main():
    dirs = [Path(a).resolve() for a in sys.argv[1:]] or sorted(p for p in (ROOT / "lattices").iterdir() if (p / "entry.toml").exists())
    for d in dirs:
        check_entry(d)
    print("ALL PASSED" if not FAILED else f"{len(FAILED)} FAILED")
    sys.exit(1 if FAILED else 0)


if __name__ == "__main__":
    main()
