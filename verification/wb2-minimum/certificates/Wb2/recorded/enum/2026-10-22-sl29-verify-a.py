"""sl29-classify 経路 (a): W_b² の 12 類の「ノルム ≤ 8 なし」を、第一の経路（fplll の列挙）から独立に確かめる。

独立な部分
  - 列挙器は自作の C（an unpublished script）。fplll を使わない。見つけたベクトルはすべて整数演算で確かめる。
  - 剰余類 B0/M' の座標は b の法 29 の列から取る（第一の経路は M' の法 29 の右核）。表の照合は座標変換をはさむ。
  - SL₂(29) の軌道は自前の像の計算と union-find。貼り合わせ Γ は L の基底の法 29 の像から直接作る。
  - 判定の論理も書き直す（x₁ = 0 の場合も別に扱う）。
借りるもの（入力。どれも整数演算で確かめてから使う）
  - B0 の形 b = G0/10 と群の生成元（commutant-Wb.sobj）、231 類の格子の基底（wb2-results.sobj）、
    枠 ι（wb_frame で見つけ、ここで ι(b⊕b)ιᵀ = (b⊕b)/29 と L ⊂ ι(B0⊕B0) を確かめる）。

コマンド
  selftest            E8・D4 の個数、小さな格子での最近ベクトルを総当たりと比べる
  prep [bs]           B0 の簡約基底（BKZ-bs）を作り、T の入力を書く。節点数の見積りも出す
  merge J             T の出力を合わせ、第一の経路の表 wbTfull-116.npz と比べ、軌道を作って保存
  decide 20,21,...    格子ごとに判定（最近ベクトルは C を子プロセスで呼ぶ）
"""
import sys, os, time, json, subprocess, importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
# 証明書の実行（2026-10-22 夕）は EEUL_VA_DIR=2026-10-22-sl29-cert で別の置き場に。基底と GSO は第二の経路と同じものを固定して使う
_DIR = os.environ.get("EEUL_VA_DIR", "2026-10-22-sl29-verify-a")
OUT = ROOT / "runs" / _DIR
BIG = ROOT / "data/large" / _DIR
SRC = ROOT / "runs/2026-10-21-sl29-classify"
ENUM = OUT / "enum"
T0 = time.time()

from sage.all import *  # noqa


def say(*a):
    print(*a, f"  [{time.time() - T0:.0f} s]", flush=True)


def build_enum():
    src = ROOT / "an unpublished script"
    if not ENUM.exists() or ENUM.stat().st_mtime < src.stat().st_mtime:
        # 浮動小数点の演算をまとめない（証明書の補題は FMA でも成り立つが、実行を再現できるように固定する）
        subprocess.run(["gcc", "-O3", "-march=native", "-fno-fast-math", "-ffp-contract=off", "-o", str(ENUM), str(src), "-lm"], check=True)


def write_T_input(path, Gm, P):
    n = Gm.nrows()
    with open(path, "w") as f:
        f.write(f"{n}\n")
        for r in Gm.rows():
            f.write(" ".join(str(int(x)) for x in r) + "\n")
        for r in P.rows():
            f.write(" ".join(str(int(x)) for x in r) + "\n")


def write_C_input(path, Gm, N, b):
    n = Gm.nrows()
    with open(path, "w") as f:
        f.write(f"{n}\n")
        for M in (Gm, N, b):
            for r in M.rows():
                f.write(" ".join(str(int(x)) for x in r) + "\n")


def read_T_output(path):
    import numpy as np
    w = np.fromfile(path, dtype=np.uint64)
    return (w >> np.uint64(8)).astype(np.int64), (w & np.uint64(255)).astype(np.int64)


def run_T(Gm, P, R, K=4, tag="t"):
    """小さな試験用: 1 プロセスで全部列挙し、(符号, ノルム) を返す。"""
    d = OUT / "selftest"; d.mkdir(parents=True, exist_ok=True)
    inp, outp, prog, ck = (d / f"{tag}.in", d / f"{tag}.bin", d / f"{tag}.json", d / f"{tag}.ckpt")
    for p in (outp, ck):
        if p.exists():
            p.unlink()
    write_T_input(inp, Gm, P)
    subprocess.run([str(ENUM), "T", str(inp), str(outp), str(prog), str(ck), str(R), str(K), "0", "1", "x"], check=True,
                   stderr=subprocess.DEVNULL)
    return read_T_output(outp)


def cmd_selftest():
    import numpy as np
    build_enum()
    # 1. E8 と D4: ノルムごとの個数（± の片方）
    E8 = matrix(ZZ, [[2, -1, 0, 0, 0, 0, 0, 0], [-1, 2, -1, 0, 0, 0, 0, 0], [0, -1, 2, -1, 0, 0, 0, -1], [0, 0, -1, 2, -1, 0, 0, 0],
                     [0, 0, 0, -1, 2, -1, 0, 0], [0, 0, 0, 0, -1, 2, -1, 0], [0, 0, 0, 0, 0, -1, 2, 0], [0, 0, -1, 0, 0, 0, 0, 2]])
    assert E8.det() == 1
    P = matrix(ZZ, 8, 8, lambda i, j: 1 if i == j else 0)
    for K in (1, 3):
        _, nm = run_T(E8, P, 6, K=K, tag=f"e8-{K}")
        cnt = {int(k): int(v) * 2 for k, v in zip(*np.unique(nm, return_counts=True))}
        say(f"E8（K={K}）: ノルムごとの個数 {cnt}（期待 2:240, 4:2160, 6:6720）")
        assert cnt == {2: 240, 4: 2160, 6: 6720}
    # 分割: J = 3 の和が全体と同じ
    d = OUT / "selftest"; write_T_input(d / "e8s.in", E8, P)
    tot = 0
    for j in range(3):
        for p in (d / f"e8s-{j}.bin", d / f"e8s-{j}.ckpt"):
            if p.exists():
                p.unlink()
        subprocess.run([str(ENUM), "T", str(d / "e8s.in"), str(d / f"e8s-{j}.bin"), str(d / f"e8s-{j}.json"), str(d / f"e8s-{j}.ckpt"),
                        "6", "3", str(j), "3", "x"], check=True, stderr=subprocess.DEVNULL)
        tot += len(read_T_output(d / f"e8s-{j}.bin")[0])
    say(f"E8 を 3 分割: {2 * tot}（期待 9120）"); assert 2 * tot == 9120
    # 2. ランダムな 7 次元格子: 類の符号とノルムを総当たりと比べる（悪い基底のまま）
    set_random_seed(1)
    for trial in range(3):
        A = random_matrix(ZZ, 7, 7, x=-3, y=4)
        while A.det() == 0:
            A = random_matrix(ZZ, 7, 7, x=-3, y=4)
        Gm = A * A.transpose()
        Pm = random_matrix(ZZ, 7, 8, x=0, y=29)
        R = 30
        cd, nm = run_T(Gm, Pm, R, K=2, tag=f"rnd{trial}")
        # 総当たり: 係数の範囲は |y_i| ≤ sqrt(R · (G^{-1})_{ii})
        Gi = Gm.inverse()
        bnd = [int(floor(sqrt(R * Gi[i, i]))) + 1 for i in range(7)]
        import itertools
        brute = []
        for yy in itertools.product(*[range(-b_, b_ + 1) for b_ in bnd]):
            v = vector(ZZ, yy)
            if v == 0:
                continue
            nv = v * Gm * v
            if nv <= R:
                brute.append((int(sum(((v * Pm)[c] % 29) * 29 ** c for c in range(8))), int(nv)))
        mine = sorted(zip(cd.tolist(), nm.tolist()))
        neg = []
        for c_, n_ in mine:
            digits = [(c_ // 29 ** j) % 29 for j in range(8)]
            neg.append((int(sum(((-d_) % 29) * 29 ** j for j, d_ in enumerate(digits))), n_))
        both = sorted(mine + neg)
        say(f"乱択 7 次元 {trial}: 総当たり {len(brute)}、自作 2×{len(mine)}、一致 {sorted(brute) == both}")
        assert sorted(brute) == both
    # 3. 最近ベクトル: 剰余類 t + Z^7·N の b(x) ≤ r2 の有無を総当たりと比べる
    for trial in range(4):
        A = random_matrix(ZZ, 6, 6, x=-3, y=4)
        while A.det() == 0:
            A = random_matrix(ZZ, 6, 6, x=-3, y=4)
        bq = A * A.transpose()
        N = random_matrix(ZZ, 6, 6, x=-2, y=3)
        while N.det() == 0:
            N = random_matrix(ZZ, 6, 6, x=-2, y=3)
        t = random_vector(ZZ, 6, x=-5, y=6)
        GN = N * bq * N.transpose()
        tau = t * N.inverse()
        # 基準: b = A Aᵀ なので b(x) = |x A|²。格子 N·A（Z^6 の中）で t·A に最も近い点を Sage の厳密な最近ベクトルで
        from sage.modules.free_module_integer import IntegerLattice
        Lc = IntegerLattice(N * A)
        v = Lc.closest_vector(t * A)
        best = (t * A - v) * (t * A - v)
        for r2 in (best - 1, best, best + 3):
            d = OUT / "selftest"
            write_C_input(d / "c.in", GN, N, bq)
            with open(d / "c.tg", "w") as f:
                f.write("k " + str(int(r2)) + " " + " ".join(repr(float(a)) for a in tau) + " " + " ".join(str(int(a)) for a in t) + "\n")
            if (d / "c.out").exists():
                (d / "c.out").unlink()
            subprocess.run([str(ENUM), "C", str(d / "c.in"), str(d / "c.tg"), str(d / "c.out"), str(d / "c.json")], check=True)
            hit = int((d / "c.out").read_text().split()[2])
            ok = (hit == -1) if r2 < best else (best <= hit <= r2)
            say(f"最近ベクトル {trial}: 総当たりの最小 {best}、半径 {r2} → {hit}  {'OK' if ok else 'NG'}")
            assert ok
    say("selftest 通過")


def load_inputs():
    d = load(str(SRC / "commutant-Wb.sobj"))
    b = (d["G0"] / 10)
    assert b.denominator() == 1
    b = b.change_ring(ZZ)
    assert b.is_symmetric() and b.det() == 29 ** 48 and all(b[i, i] % 2 == 0 for i in range(56))
    acts = [g.change_ring(ZZ) for g in d["acts"]]
    for g in acts:
        assert g * b * g.transpose() == b, "生成元が b を保たない"
    return d, b, acts


def class_matrix(b):
    """B0/M'（M' = 29 b^{-1} Z^56）の座標: b の法 29 の列から独立な 8 本。x の類 = x·P0 mod 29。"""
    F = GF(29)
    bF = b.change_ring(F)
    piv = bF.pivots()
    assert len(piv) == 8, len(piv)
    P0 = b.matrix_from_columns(piv)
    Mp = 29 * b.inverse(); assert Mp.denominator() == 1
    assert (Mp.change_ring(ZZ) * P0).change_ring(F) == 0  # M' は類 0
    return P0, Mp.change_ring(ZZ)


def cmd_prep(bs="50", nrand="12"):
    from fpylll import IntegerMatrix, GSO, LLL, BKZ
    from fpylll.algorithms.bkz2 import BKZReduction
    build_enum()
    d, b, acts = load_inputs()
    P0, Mp = class_matrix(b)
    n = 56
    A = IntegerMatrix.from_matrix([[int(x) for x in r] for r in b.rows()])
    U = IntegerMatrix.identity(n)
    M = GSO.Mat(A, U=U, gram=True, float_type="ld"); M.update_gso(); LLL.Reduction(M)()
    R = 116.5

    def estimate():
        M.update_gso()
        r = [M.get_r(i, i) for i in range(n)]
        # ガウスの発見法: 段 k 以上の部分木の節点 ≈ V_{n-k}(√R) / Π_{i ≥ k} √r_i、± で半分
        from math import lgamma, pi, log, exp
        tot = 0.0
        for k in range(n):
            dim = n - k
            lv = dim / 2 * log(pi) - lgamma(dim / 2 + 1) + dim / 2 * log(R) - sum(0.5 * log(x) for x in r[k:])
            tot += exp(lv)
        return tot / 2, r
    for k in [20, 30, 40, 50]:
        t = time.time()
        BKZReduction(M)(BKZ.Param(block_size=k, max_loops=8, strategies=BKZ.DEFAULT_STRATEGY))
        est, r = estimate()
        say(f"BKZ-{k}: 見積り節点 {est:.3e}、r_0 = {r[0]:.1f}、r_55 = {r[-1]:.2f}  ({time.time() - t:.0f} s)")
    # 乱択でかき混ぜて BKZ-bs をかけ直し、見積りの最小の基底を採る（基底の選び方は正しさに関係しない）
    Um = matrix(ZZ, n, n, lambda i, j: U[i, j]); best_est = est
    set_random_seed(0)
    for trial in range(int(nrand)):
        Lw = matrix(ZZ, n, n, lambda i, j: 1 if i == j else (ZZ.random_element(-1, 2) if i > j else 0))
        Uw_ = matrix(ZZ, n, n, lambda i, j: 1 if i == j else (ZZ.random_element(-1, 2) if i < j else 0))
        W = Lw * Uw_; assert abs(W.det()) == 1
        Uw = W * Um
        A2 = IntegerMatrix.from_matrix([[int(x) for x in r_] for r_ in (Uw * b * Uw.transpose()).rows()])
        U = IntegerMatrix.identity(n)
        M = GSO.Mat(A2, U=U, gram=True, float_type="ld"); M.update_gso(); LLL.Reduction(M)()
        for k in (30, 40, int(bs)):
            BKZReduction(M)(BKZ.Param(block_size=k, max_loops=8, strategies=BKZ.DEFAULT_STRATEGY))
        est, r = estimate()
        say(f"  乱択 {trial}: 見積り節点 {est:.3e}")
        if est < best_est:
            best_est = est; Um = matrix(ZZ, n, n, lambda i, j: U[i, j]) * Uw
    say(f"採用: 見積り節点 {best_est:.3e}")
    assert abs(Um.det()) == 1
    Gm = Um * b * Um.transpose()
    Pr = (Um * P0).apply_map(lambda x: x % 29)
    write_T_input(OUT / "T116.in", Gm, Pr)
    save(dict(Um=Um, P0=P0, Gm=Gm, Pr=Pr), str(OUT / "T116-basis.sobj"))
    say(f"保存 T116.in（BKZ-{bs} の基底、|det U| = 1、Gram = U b Uᵀ を整数で）")


def neg_codes(c):
    import numpy as np
    pw = 29 ** np.arange(8, dtype=np.int64)
    return ((-((c[:, None] // pw[None, :]) % 29)) % 29) @ pw


def min_by_code(c, m):
    import numpy as np
    o = np.lexsort((m, c)); c, m = c[o], m[o]
    first = np.ones(len(c), dtype=bool); first[1:] = c[1:] != c[:-1]
    return c[first], m[first]


def orbits_of(codes, mats):
    """codes（昇順）の上の群（mats: 8×8 法 29、行ベクトルに右から）の軌道。union-find（numpy で半分ずつ縮める）。"""
    import numpy as np
    pw = 29 ** np.arange(8, dtype=np.int64)
    N = len(codes)
    parent = np.arange(N, dtype=np.int64)
    imgs = []
    for A in mats:
        An = np.array([[int(x) for x in r] for r in A.rows()], dtype=np.int64)
        idx = np.empty(N, dtype=np.int64)
        for s in range(0, N, 1 << 20):
            dg = (codes[s:s + (1 << 20), None] // pw[None, :]) % 29
            im = ((dg @ An) % 29) @ pw
            ii = np.searchsorted(codes, im)
            assert (ii < N).all() and (codes[np.minimum(ii, N - 1)] == im).all(), "表が群で閉じていない"
            idx[s:s + len(im)] = ii
        imgs.append(idx)

    def find_all(p):
        while True:
            q = p[p]
            if (q == p).all():
                return p
            p = q
    while True:
        changed = False
        for idx in imgs:
            ra = find_all(parent); rb = ra[idx]
            lo = np.minimum(ra, rb); hi = np.maximum(ra, rb)
            m = lo != hi
            if m.any():
                changed = True
                # 根 hi を lo へ（同じ根に複数の lo が来たら最小を採る）
                tgt = np.full(N, N, dtype=np.int64)
                np.minimum.at(tgt, hi[m], lo[m])
                sel = tgt < N
                parent[sel] = np.minimum(parent[sel], tgt[sel])
                parent = find_all(parent)
        if not changed:
            break
    roots = find_all(parent)
    _, lab = np.unique(roots, return_inverse=True)
    return lab


def class_action(acts, P0):
    """g（B0 の座標、行ベクトルに右から）が類に引き起こす 8×8 行列 A_g: x·g·P0 = (x·P0)·A_g（法 29）。"""
    F = GF(29)
    P0F = P0.change_ring(F)
    piv = P0F.transpose().pivots()  # P0 の 8 行が独立な位置
    S = P0F.matrix_from_rows(piv)
    out = []
    for g in acts:
        X = (g.change_ring(F) * P0F)
        Ag = S.inverse() * X.matrix_from_rows(piv)
        assert P0F * Ag == X, "類への作用が well-defined でない"
        out.append(Ag)
    return out


def cmd_merge(J="6"):
    import numpy as np
    J = int(J)
    d, b, acts = load_inputs()
    st = load(str(OUT / "T116-basis.sobj")); P0 = st["P0"]
    cs, ms = [], []
    for j in range(J):
        ck = (BIG / f"T116-{j}of{J}.ckpt").read_text().split()
        c, m = read_T_output(BIG / f"T116-{j}of{J}.bin")
        assert len(c) == int(ck[2]), "出力と再開点の解の数が合わない"
        # 点検の指摘 8: 全担当が最後まで済んだことを確かめる（進捗 JSON の finished と接頭辞の総数）
        pj = json.loads((OUT / f"T116-progress-{j}of{J}.json").read_text())
        assert pj["state"] == "finished" and int(ck[0]) == int(pj["total_prefixes"]) == int(pj["done_prefix_index"]), f"部分 {j} が完了していない"
        if len(ck) >= 6:
            assert int(ck[5]) == int(ck[0]), f"部分 {j} の再開点の接頭辞の総数が合わない"
        cs.append(c); ms.append(m)
        say(f"部分 {j}: 解 {len(c)}（浮動小数点だけ通った {ck[3]}）、接頭辞 {ck[0]} まで")
    c = np.concatenate(cs); m = np.concatenate(ms)
    nsol = len(c)
    c, m = min_by_code(np.concatenate([c, neg_codes(c)]), np.concatenate([m, m]))
    cnt = {int(k): int(v) for k, v in zip(*np.unique(np.concatenate(ms), return_counts=True))}
    say(f"自作の T₁₁₆: ベクトル 2×{nsol}（ノルムごと ±片方 {cnt}）、類 {len(c)}、b の最小 {int(m.min())}")
    Aq = class_action(acts, P0)
    lab = orbits_of(c, Aq)
    k = int(lab.max()) + 1
    omin = np.full(k, 10 ** 9); np.minimum.at(omin, lab, m); omax = np.zeros(k, dtype=np.int64); np.maximum.at(omax, lab, m)
    assert (omin == omax).all(), "類の最小が軌道で一定でない"  # decide の代表の取り方がこれに頼る
    say(f"SL₂(29) 軌道 {k}、類の最小が軌道で一定 {bool((omin == omax).all())}、軌道の最小の分布 "
        f"{ {int(a): int(v) for a, v in zip(*np.unique(omin, return_counts=True))} }")
    np.savez(BIG / "T116-mine.npz", codes=c, mins=m, orbit=lab)
    # 第一の経路の表と照合: 第一の経路の符号は x·Q（wb_quotient の Q）。P0 = Q·A となる A で変換する
    spec = importlib.util.spec_from_file_location("cls", ROOT / "an unpublished script")
    cls = importlib.util.module_from_spec(spec); spec.loader.exec_module(cls)
    Q, _ = cls.wb_quotient(b)
    F = GF(29)
    A = Q.solve_right(P0.change_ring(F))
    assert Q * A == P0.change_ring(F) and A.is_invertible()
    z = np.load(ROOT / "data/large/2026-10-21-sl29-classify/wbTfull-116.npz")
    pw = 29 ** np.arange(8, dtype=np.int64)
    An = np.array([[int(x) for x in r] for r in A.rows()], dtype=np.int64)
    theirs = ((((z["codes"][:, None] // pw[None, :]) % 29) @ An) % 29) @ pw
    o = np.argsort(theirs); theirs, tm = theirs[o], z["mins"][o]
    same = len(theirs) == len(c) and bool((theirs == c).all())
    say(f"第一の経路の表（fplll）との照合: 類 {len(theirs)} 対 {len(c)}、類の集合が一致 {same}"
        + (f"、最小が一致 {bool((tm == m).all())}" if same else ""))
    json.dump(dict(vectors_half=nsol, classes=int(len(c)), orbits=k, min=int(m.min()), same_as_fplll=same,
                   mins_same=bool((tm == m).all()) if same else None), open(OUT / "merge.json", "w"))


def fplll_table_in_my_codes(b, acts, P0):
    """試運転用: 第一の経路の表 wbTfull-116.npz を自分の類の座標に直し、軌道は自前で付け直す。"""
    import numpy as np
    spec = importlib.util.spec_from_file_location("cls", ROOT / "an unpublished script")
    cls = importlib.util.module_from_spec(spec); spec.loader.exec_module(cls)
    Q, _ = cls.wb_quotient(b)
    F = GF(29)
    A = Q.solve_right(P0.change_ring(F)); assert Q * A == P0.change_ring(F) and A.is_invertible()
    z = np.load(ROOT / "data/large/2026-10-21-sl29-classify/wbTfull-116.npz")
    pw = 29 ** np.arange(8, dtype=np.int64)
    An = np.array([[int(x) for x in r] for r in A.rows()], dtype=np.int64)
    c = ((((z["codes"][:, None] // pw[None, :]) % 29) @ An) % 29) @ pw
    o = np.argsort(c); c, m = c[o], z["mins"][o]
    lab = orbits_of(c, class_action(acts, P0))
    return c, m, lab


def cmd_decide(only="20,21,42,52,63,66,83,104,127,137,139,176", tag="a", table="mine"):
    """格子ごとに: ノルム ≤ 8 ⇔ (x₁, x₂) ∈ L∖0、b(x₁) + b(x₂) ≤ 232（ι の座標）。
    場合分け（s は b の小さい側）:
      (i)  x_s = 0: x_t ∈ L ∩ (0 ⊕ B0)、類は Γ ∩ (0 ⊕ V) の 0 でない元（0 なら x_t ∈ M'、b ≥ 290）。半径 232 の最近ベクトル。
      (ii) x_s ≠ 0: 類 c_s ≠ 0（0 なら b ≥ 290 > 116）で m(c_s) ≤ 116 → T₁₁₆ の表にある。G は Γ に対角に働き m は軌道で一定なので
           c_s は軌道の代表で足りる。相手 c_t は c_s の上のファイバー全部: c_t = 0 → x_t = 0 が取れる（ノルム ≤ 4）、
           表にある → m(c_t)、無い → m(c_t) ≥ 118 なので m(c_s) ≤ 114 のときだけ半径 232 − m(c_s) の最近ベクトル。"""
    import numpy as np, itertools
    from sage.all import block_diagonal_matrix
    build_enum()
    F = GF(29)
    d, b, acts = load_inputs()
    O = d["order"]
    P0, Mp = class_matrix(b)
    if table == "mine":
        z = np.load(BIG / "T116-mine.npz"); tc, tm, lab = z["codes"], z["mins"], z["orbit"]
    else:
        tc, tm, lab = fplll_table_in_my_codes(b, acts, P0)
    reps = {}
    for cd, m_, o_ in zip(tc.tolist(), tm.tolist(), lab.tolist()):
        if o_ not in reps:
            reps[o_] = (m_, cd)
    reps = sorted(reps.values())
    Aq = class_action(acts, P0)
    An = [np.array([[int(x) for x in r] for r in A.rows()], dtype=np.int64) for A in Aq]
    pw = 29 ** np.arange(8, dtype=np.int64)
    say(f"自作の表: 類 {len(tc)}、軌道 {len(reps)}")
    dec = lambda cd: vector(F, [(int(cd) // 29 ** j) % 29 for j in range(8)])
    enc = lambda v: int(sum(int(v[j]) * 29 ** j for j in range(8)))

    def lookup(code):
        i = int(np.searchsorted(tc, code))
        return int(tm[i]) if i < len(tc) and tc[i] == code else None

    def orbit_key(code):
        seen = np.array([code], dtype=np.int64); front = seen
        while len(front):
            dg = (front[:, None] // pw[None, :]) % 29
            new = np.unique(np.concatenate([((dg @ A) % 29) @ pw for A in An]))
            new = new[~np.isin(new, seen)]
            seen = np.concatenate([seen, new]); front = new
        return int(seen.min())
    # M' の簡約基底（最近ベクトル用）
    from fpylll import IntegerMatrix, GSO, LLL, BKZ
    from fpylll.algorithms.bkz2 import BKZReduction
    cvpf = OUT / "Mprime.sobj"
    if cvpf.exists():
        NN = load(str(cvpf))
    else:
        A_ = IntegerMatrix.from_matrix([[int(x) for x in r] for r in (Mp * b * Mp.transpose()).rows()])
        U = IntegerMatrix.identity(56)
        M = GSO.Mat(A_, U=U, gram=True, float_type="ld"); M.update_gso(); LLL.Reduction(M)()
        for k in (20, 30, 40, 50):
            BKZReduction(M)(BKZ.Param(block_size=k, max_loops=4, strategies=BKZ.DEFAULT_STRATEGY))
        NN = matrix(ZZ, 56, 56, lambda i, j: U[i, j]) * Mp
        save(NN, str(cvpf))
    assert abs(NN.det()) == abs(Mp.det()) and (NN * Mp.inverse()).denominator() == 1 and (Mp * NN.inverse()).denominator() == 1
    GN = NN * b * NN.transpose()
    NNi = NN.inverse()
    cin = OUT / f"cvp-{tag}.in"; write_C_input(cin, GN, NN, b)  # ジョブごとに別のファイル（同時に書かない）
    # 類 → 持ち上げ: x·P0 = c となる整数の x
    P0F = P0.change_ring(F)
    piv = P0F.transpose().pivots(); Sx = P0F.matrix_from_rows(piv).inverse()

    def lift(cv):
        w = cv * Sx  # 行 piv の位置の係数
        x = vector(ZZ, 56)
        for i_, p_ in enumerate(piv):
            x[p_] = int(w[i_])
        assert (x.change_ring(F) * P0F) == cv
        return x
    spec = importlib.util.spec_from_file_location("cls", ROOT / "an unpublished script")
    cls = importlib.util.module_from_spec(spec); spec.loader.exec_module(cls)
    R2 = load(str(SRC / "wb2-results.sobj"))
    bb = block_diagonal_matrix([b, b])
    resf = OUT / f"decide-{tag}.json"
    res = json.loads(resf.read_text()) if resf.exists() else {}
    for li in [int(x) for x in only.split(",")]:
        if str(li) in res:
            continue
        t0 = time.time()
        Bz = R2["results"][li]["basis"]
        Gram = Bz * bb * Bz.transpose()
        assert Gram.denominator() == 1 and Gram.det() == 1 and all(Gram[i, i] % 2 == 0 for i in range(112)), "L が偶ユニモジュラーでない"
        Q, _ = cls.wb_quotient(b)
        _, Iota, _, _ = cls.wb_frame(Bz, b, O, Mp, Q, F)
        assert Iota * bb * Iota.transpose() == block_diagonal_matrix([b / 29, b / 29])
        X = Bz * Iota.inverse(); assert X.denominator() == 1; X = X.change_ring(ZZ)
        assert (X * bb * X.transpose()) / 29 == Gram  # ノルムは (b(x₁) + b(x₂))/29
        # M' ⊕ M' ⊂ L と Γ = L/(M'⊕M')
        Xi = X.inverse()
        for blk in (block_diagonal_matrix([Mp, matrix.zero(ZZ, 56)]), block_diagonal_matrix([matrix.zero(ZZ, 56), Mp])):
            assert (blk * Xi).denominator() == 1, "M' ⊕ M' ⊄ L"
        Gam = matrix(F, [list(r[:56].change_ring(F) * P0F) + list(r[56:].change_ring(F) * P0F) for r in X.rows()]).row_space().basis_matrix()
        assert Gam.nrows() == 8 and abs(X.det()) * 29 ** 8 == abs(Mp.det()) ** 2, "Γ の次元・指数が合わない"
        # G 不変
        for A in Aq:
            AA = block_diagonal_matrix([A, A])
            assert (Gam * AA).row_space() == Gam.row_space()
        hit = None; targets = {}; nlook = 0; best = 10 ** 9; info = {}
        for s_ in (0, 1):
            perm = list(range(8, 16)) + list(range(8)) if s_ else list(range(16))
            Gs = Gam.matrix_from_columns(perm)
            Ks = Gs.matrix_from_columns(range(8)); Kt = Gs.matrix_from_columns(range(8, 16))
            ker = Ks.left_kernel().basis_matrix()
            K0 = (ker * Kt).row_space().basis_matrix() if ker.nrows() else matrix(F, 0, 8)  # Γ ∩ (0 ⊕ V)
            info[f"dim_Gamma_cap_side{1 - s_}"] = int(K0.nrows())
            fib = [sum((int(t_) * K0.row(i_) for i_, t_ in enumerate(tt)), vector(F, 8)) for tt in itertools.product(range(29), repeat=K0.nrows())]
            # (i) x_s = 0
            for f_ in fib:
                if hit is not None:
                    break  # 有無だけが要る
                if f_ == 0:
                    continue
                c2 = enc(f_); m2 = lookup(c2)
                if m2 is not None:
                    hit = dict(case="i", m1=0, m2=m2); continue
                key = orbit_key(c2)
                if key not in targets or targets[key][0] < 232:
                    targets[key] = (232, f_)
            # (ii)
            for m1, c1 in reps:
                if hit is not None:
                    break
                try:
                    a = Ks.solve_left(dec(c1))
                except ValueError:
                    continue
                for f_ in fib:
                    if hit is not None:
                        break
                    c2v = a * Kt + f_; c2 = enc(c2v); nlook += 1
                    m2 = 0 if c2 == 0 else lookup(c2)
                    if m2 is not None:
                        best = min(best, m1 + m2)
                        if m1 + m2 <= 232 and hit is None:
                            hit = dict(case="ii-table", side=s_, m1=m1, m2=m2)
                        continue
                    r2 = 232 - m1
                    if r2 < 118:
                        continue
                    key = orbit_key(c2)
                    if key not in targets or targets[key][0] < r2:
                        targets[key] = (r2, c2v)
        say(f"格子 {li}: {info}、表の引き当て {nlook}、表の範囲の最小 {best}、最近ベクトルの目標 {len(targets)} 軌道"
            f"（半径 {sorted(set(v[0] for v in targets.values()))}）")
        ncv = 0
        if hit is None and targets:
            tg = OUT / f"cvp-{tag}-{li}.tg"; co = OUT / f"cvp-{tag}-{li}.out"; cp = OUT / f"cvp-{tag}-{li}.json"
            if not tg.exists():
                with open(str(tg) + ".tmp", "w") as f:
                    for key, (r2, cv) in sorted(targets.items(), key=lambda kv: kv[1][0]):
                        t = lift(cv)
                        tau = t * NNi
                        f.write(f"{key} {r2} " + " ".join(repr(float(a)) for a in tau) + " " + " ".join(str(int(a)) for a in t) + "\n")
                os.rename(str(tg) + ".tmp", tg)
            env = dict(os.environ)
            if (OUT / "gso-cvp.txt").exists():
                env["EEUL_GSO"] = str(OUT / "gso-cvp.txt")  # 証明書の実行: 誤差の補題の対象にした GSO を読む
            subprocess.run([str(ENUM), "C", str(cin), str(tg), str(co), str(cp)], check=True, env=env)
            lines = [l_.split() for l_ in co.read_text().splitlines()]
            ncv = len(lines)
            # 点検の指摘 11: 出力の各行が目標ファイルの同じ行の (鍵, 半径) と一致すること
            tgl = [l_.split()[:2] for l_ in tg.read_text().splitlines()]
            assert all(l_[:2] == tgl[i_] for i_, l_ in enumerate(lines)), "最近ベクトルの出力が目標と食い違う"
            h = [l_ for l_ in lines if int(l_[2]) >= 0]
            if h:
                key, r2, hn = h[0][0], int(h[0][1]), int(h[0][2])
                hit = dict(case="ii-cvp", key=int(key), r2=r2, m2=hn)
            else:
                assert ncv == len(targets), f"最近ベクトルの出力が足りない {ncv} / {len(targets)}"
            secs = [float(l_[4]) for l_ in lines]
            say(f"  最近ベクトル {ncv} 回（中央値 {sorted(secs)[len(secs) // 2]:.1f} s、最大 {max(secs):.1f} s）")
        res[str(li)] = dict(hit=hit, best_table=int(best), nlook=nlook, ncvp=ncv, targets=len(targets), **info,
                            secs=int(time.time() - t0))
        say(f"格子 {li}: " + (f"ノルム ≤ 8 あり {hit}" if hit else "ノルム ≤ 8 なし") + f"  [{time.time() - t0:.0f} s]")
        tmp = str(resf) + ".tmp"; open(tmp, "w").write(json.dumps(res, ensure_ascii=False)); os.rename(tmp, resf)
    say(f"まとめ: あり {[k for k, v in res.items() if v['hit']]}、なし {[k for k, v in res.items() if not v['hit']]}")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); BIG.mkdir(parents=True, exist_ok=True)
    cmd = sys.argv[1]
    globals()["cmd_" + cmd](*sys.argv[2:])
