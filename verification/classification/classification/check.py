#!/usr/bin/env python3
"""Check the disposition table of all candidate lattices (Python 3.11+, standard library only, exact integers).

What is checked (see README.md for the sets that are counted):
  files      SHA-256 of every data file against classification/SHA256SUMS (and construction/W_b2/SHA256SUMS for B0, S).
  Gram       every candidate Gram matrix is rebuilt or read; it is symmetric, even, positive definite (all leading
             principal minors > 0, Bareiss) and has determinant 1.  W_b^2: rebuilt from its Lagrangian on B0 _|_ B0; the
             lattice is checked to be S-invariant (diagonal action of construction/W_b2/base-S.txt, modulo 29).
  witness    every witness w is a non-zero integer vector with w G w^T <= 8 (the norm is printed); a fixed-sublattice
             witness also has h G h^T = G, K h = K and w = v K for the stored h, K, v.
  isometry   every stored isometry U satisfies U G_from U^T = G_to and det U = +-1; witnesses transported along an
             isometry are checked on their own Gram.
  links      the extremal candidates are the published lattices: an isometry to lattices/L112.kk/gram.txt (W_a^2),
             equality of the Lagrangian with construction/W_b2/L112.kk-basis.txt (W_b^2; check/construction.py then
             relates that basis to lattices/L112.kk/gram.txt), equality with lattices/L112.15/candidate-18-gram.txt (U_112).
  isometries.tsv lists each isometry once with its direction and the SHA-256 of both Gram matrices (canonical text).
  controls   four negative controls must fail: an isometry applied to the wrong pair, the identity between candidates
             18 and 41, a witness read in its partner's Gram matrix without the isometry, a perturbed Gram matrix.
  accounting each branch's index set is exactly 0..N-1, each index has exactly one disposition, every disposition has
             its evidence, no identifier of one branch appears in another, and the counts are those of README.md.
Not checked here: extremality of the remaining lattices (certificates elsewhere), that the candidate lists
are complete (that is proved in the paper), that distinct indices are distinct
S-isomorphism classes.

Run:  python3 classification/check.py [-j JOBS]        (about 40 s with 8 processes, 2 min with -j 1)
Last line on success: ALL CANDIDATES ACCOUNTED FOR
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

if not __debug__:
    sys.exit("assertions are needed: run without -O")

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
FAILED = []
T0 = time.time()


def ok(cond, msg):
    print(("  [ok]   " if cond else "  [FAIL] ") + msg, flush=True)
    if not cond:
        FAILED.append(msg)
    return cond


# ---------------------------------------------------------------- reading
def text(path):
    path = Path(path)
    if path.suffix == ".gz":
        with gzip.open(path, "rt") as f:
            return f.read()
    return path.read_text()


def ints_of(lines):
    return [[int(t) for t in l.split()] for l in lines if l.strip() and not l.startswith("#")]


def read_matrix(path):
    return ints_of(text(path).splitlines())


def read_sections(path):
    """Sections '@name' followed by rows of integers."""
    out, cur = {}, None
    for l in text(path).splitlines():
        if l.startswith("#") or not l.strip():
            continue
        if l.startswith("@"):
            cur = l[1:].strip(); out[cur] = []
        else:
            out[cur].append([int(t) for t in l.split()])
    return out


def read_tsv(path):
    """Tab-separated table; the header is the first line containing a tab (a leading '# ' is dropped)."""
    lines = [l for l in Path(path).read_text().splitlines() if l.strip()]
    h = next(i for i, l in enumerate(lines) if "\t" in l)
    header = lines[h].removeprefix("# ").split("\t")
    return [dict(zip(header, l.split("\t"))) for l in lines[h + 1:] if not l.startswith("#")]


# ---------------------------------------------------------------- arithmetic
def T(A):
    return [list(r) for r in zip(*A)]


def mul(A, B):
    Bt = list(zip(*B))
    return [[sum(map(int.__mul__, r, c)) for c in Bt] for r in A]


def vecmat(v, A):
    return [sum(map(int.__mul__, v, c)) for c in zip(*A)]


def norm(v, G):
    return sum(map(int.__mul__, vecmat(v, G), v))


def leading_minors_det(A):
    """(all leading principal minors > 0, determinant) by Bareiss elimination without pivoting."""
    M = [r[:] for r in A]
    n, prev = len(M), 1
    for k in range(n):
        p = M[k][k]
        if p <= 0:
            return False, None
        Mk = M[k]
        for i in range(k + 1, n):
            Mi = M[i]; m = Mi[k]
            for j in range(k + 1, n):
                Mi[j] = (p * Mi[j] - m * Mk[j]) // prev
        prev = p
    return True, M[n - 1][n - 1]


def det(A):
    M = [r[:] for r in A]
    n, sign, prev = len(M), 1, 1
    for k in range(n - 1):
        if M[k][k] == 0:
            p = next((i for i in range(k + 1, n) if M[i][k] != 0), None)
            if p is None:
                return 0
            M[k], M[p] = M[p], M[k]; sign = -sign
        Mk = M[k]; pk = Mk[k]
        for i in range(k + 1, n):
            Mi = M[i]; m = Mi[k]
            for j in range(k + 1, n):
                Mi[j] = (pk * Mi[j] - m * Mk[j]) // prev
        prev = pk
    return sign * M[n - 1][n - 1]


def gram_sha256(G):
    """SHA-256 of the canonical text of a matrix: rows of space-separated integers, each followed by a newline."""
    return hashlib.sha256("".join(" ".join(map(str, r)) + "\n" for r in G).encode()).hexdigest()


def gram_props(G):
    n = len(G)
    sym = all(G[i][j] == G[j][i] for i in range(n) for j in range(i))
    even = all(G[i][i] % 2 == 0 for i in range(n))
    pd, d = leading_minors_det(G)
    return sym, even, pd, d


# ---------------------------------------------------------------- W_b^2 rebuild
def wb_basis29(R):
    """29 * (basis of L): for each column c, the RREF row with pivot c if c is a pivot column, else 29 e_c."""
    n = len(R[0])
    piv = {}
    for r in R:
        p = next(k for k in range(n) if r[k])
        assert r[p] == 1
        piv[p] = r
    return [piv[c] if c in piv else [29 * (k == c) for k in range(n)] for c in range(n)]


def wb_gram(R, b):
    Z = wb_basis29(R)
    n0 = len(b)
    Zb = [vecmat(z[:n0], b) + vecmat(z[n0:], b) for z in Z]          # Z (b + b)
    G841 = mul(Zb, T(Z))
    if any(x % 841 for r in G841 for x in r):
        return None
    return [[x // 841 for x in r] for r in G841]


def rref_mod(rows, p=29):
    M = [[x % p for x in r] for r in rows]
    out, col, n = [], 0, len(M[0]) if M else 0
    r0 = 0
    for c in range(n):
        piv = next((i for i in range(r0, len(M)) if M[i][c]), None)
        if piv is None:
            continue
        M[r0], M[piv] = M[piv], M[r0]
        inv = pow(M[r0][c], -1, p)
        M[r0] = [x * inv % p for x in M[r0]]
        for i in range(len(M)):
            if i != r0 and M[i][c]:
                f = M[i][c]
                M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r0])]
        r0 += 1
    return M[:r0]


def wb_invariant(R, gens):
    """L/(B0+B0) (rows of R over F_29) is stable under g + g for the generators g."""
    piv = [next(k for k in range(len(r)) if r[k]) for r in R]
    n0 = len(gens[0])
    for g in gens:
        for r in R:
            x = [(a) % 29 for a in vecmat(r[:n0], g) + vecmat(r[n0:], g)]
            for p, rr in zip(piv, R):
                if x[p]:
                    f = x[p]; x = [(a - f * c) % 29 for a, c in zip(x, rr)]
            if any(x):
                return False
    return True


# ---------------------------------------------------------------- jobs (run in worker processes)
def job_gram(args):
    kind, key, src = args
    if kind == "file":
        G = read_matrix(src)
        extra = None
    else:                                   # W_b^2: src = (R, b, gens)
        R, b, gens = src
        G = wb_gram(R, b)
        if G is None:
            return key, None, (False, False, False, None), False
        extra = wb_invariant(R, gens)
    return key, G, gram_props(G), extra


def job_fixed(args):
    key, path, G = args
    s = read_sections(path)
    h, K, v, w = s["h"], s["K"], s["v"][0], s["w"][0]
    c1 = mul(mul(h, G), T(h)) == G
    c2 = mul(K, h) == K
    c3 = vecmat(v, K) == w
    one = [[int(i == j) for j in range(len(h))] for i in range(len(h))]
    p, order = h, 1                         # the order of h (0 if it is larger than 60)
    while p != one and order <= 60:
        p, order = mul(p, h), order + 1
    return key, c1, c2, c3, w, len(K), order if p == one else 0


def job_iso(args):
    key, U, Gfrom, Gto = args
    return key, mul(mul(U, Gfrom), T(U)) == Gto, det(U)


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-j", "--jobs", type=int, default=os.cpu_count() or 1)
    jobs = ap.parse_args().jobs
    pool = ProcessPoolExecutor(max_workers=jobs)

    print("files (SHA-256)")
    bad = [name for h, name in (l.split() for l in open(HERE / "SHA256SUMS"))
           if hashlib.sha256((HERE / name).read_bytes()).hexdigest() != h]
    nfiles = sum(1 for _ in open(HERE / "SHA256SUMS"))
    ok(not bad, f"{nfiles} files of classification/ match SHA256SUMS" + (f"; mismatches: {bad}" if bad else ""))
    CON = ROOT / "construction/W_b2"
    sums = dict(reversed(l.split()) for l in open(CON / "SHA256SUMS"))
    for name in ("base-gram.txt", "base-S.txt"):
        ok(hashlib.sha256((CON / name).read_bytes()).hexdigest() == sums[name], f"construction/W_b2/{name} matches its SHA256SUMS")
    names = {e["id"]: e for e in json.load(open(ROOT / "lattices/index.json"))}

    def published_gram(lid, fname="gram.txt"):
        p = ROOT / "lattices" / lid / fname
        if fname == "gram.txt":
            ok(hashlib.sha256(p.read_bytes()).hexdigest() == names[lid]["gram_sha256"], f"lattices/{lid}/gram.txt has the SHA-256 of lattices/index.json")
        return read_matrix(p)

    types = read_tsv(HERE / "types.tsv")
    branches = {}
    for br in ("Wa2", "Wb2", "U112", "other"):
        branches[br] = read_tsv(HERE / br / "candidates.tsv")
    grams = {}                                    # id -> Gram
    evidence = {}                                 # id -> list of checked facts

    def note(cid, fact):
        evidence.setdefault(cid, set()).add(fact)

    # ---------------- Gram matrices
    print("\nGram matrices")
    tasks = []
    for br in ("Wa2", "U112", "other"):
        for r in branches[br]:
            tasks.append(("file", r["id"], str(HERE / br / r["gram"])))
    b = read_matrix(CON / "base-gram.txt")
    Sg = read_matrix(CON / "base-S.txt")
    gens = [Sg[k * 56:(k + 1) * 56] for k in range(len(Sg) // 56)]
    lag = read_sections(HERE / "Wb2/lagrangians.txt.gz")
    for r in branches["Wb2"]:
        tasks.append(("wb", r["id"], (lag[f"class {r['index']}"], b, gens)))
    stats = {}
    for key, G, (sym, even, pd, d), extra in pool.map(job_gram, tasks, chunksize=2):
        grams[key] = G
        good = sym and even and pd and d == 1 and (extra is None or extra)
        stats.setdefault(key.split(":")[0], []).append(good)
        if not good:
            ok(False, f"{key}: symmetric {sym}, even {even}, positive definite {pd}, det {d}" + ("" if extra is None else f", S-invariant {extra}"))
        else:
            note(key, "gram")
    for br, v in stats.items():
        extra = " (rebuilt from the Lagrangian on B0 _|_ B0; S-invariant modulo 29)" if br == "Wb2" else ""
        ok(all(v), f"{br}: {len(v)} Gram matrices symmetric, even, positive definite, det 1{extra}")

    # ---------------- witnesses
    print("\nwitnesses")
    wit_files = {"Wa2": ["witnesses.tsv"], "Wb2": ["witnesses.tsv"], "U112": ["witnesses-sieve.tsv"], "other": ["witnesses.tsv"]}
    norms = {}
    wvec = {}
    for br, files in wit_files.items():
        for f in files:
            for row in read_tsv(HERE / br / f):
                idx = row.get("class", row.get("candidate", row.get("id")))
                cid = idx if ":" in idx else f"{br}:{idx}"
                w = [int(t) for t in row[[k for k in row if k.startswith("w ")][0]].split()]
                G = grams.get(cid)
                if G is None or len(w) != len(G):
                    ok(False, f"{cid}: witness without a Gram matrix of the right size"); continue
                nv = norm(w, G)
                if any(w) and 0 < nv <= 8 and int(row["norm"]) == nv:
                    norms.setdefault(br, []).append(nv); note(cid, "witness"); wvec[cid] = w
                else:
                    ok(False, f"{cid}: witness norm {nv}, listed {row['norm']}")
    fixed_tasks = []
    for br, sub in (("Wa2", "fixed"), ("U112", "fixed")):
        for p in sorted((HERE / br / sub).glob("*.txt.gz")):
            idx = str(int(p.name.split("-")[1].split(".")[0]))
            cid = f"{br}:{idx}"
            fixed_tasks.append((cid, str(p), grams[cid]))
    orders = {}
    for cid, c1, c2, c3, w, dim, order in pool.map(job_fixed, fixed_tasks):
        G = grams[cid]; nv = norm(w, G)
        good = c1 and c2 and c3 and any(w) and 0 < nv <= 8 and order > 1
        key = (cid.split(":")[0], order, dim, nv)
        orders[key] = orders.get(key, 0) + 1
        if good:
            note(cid, "witness"); note(cid, "fixed"); norms.setdefault(cid.split(":")[0] + " (fixed)", []).append((dim, nv))
            if cid in wvec and wvec[cid] != w:
                ok(False, f"{cid}: the witness of the table differs from @w of the fixed-sublattice file")
            wvec.setdefault(cid, w)
        else:
            ok(False, f"{cid}: fixed-sublattice witness: h G h^T = G {c1}, K h = K {c2}, w = v K {c3}, norm {nv}, order of h {order}")
    ok({k: v for k, v in orders.items() if k[0] == "U112"} == {("U112", 5, 24, 8): 60, ("U112", 2, 56, 8): 4},
       f"(branch, order of h, rank of K, norm): number {dict(sorted(orders.items()))}")
    for br, v in norms.items():
        if "(fixed)" in br:
            dims = sorted(set(d for d, _ in v))
            ok(True, f"{br}: {len(v)} witnesses w = v K in fixed lattices K (dimensions {dims}) of automorphisms h; norms {sorted(set(n for _, n in v))}")
        else:
            ok(True, f"{br}: {len(v)} witnesses, non-zero, norms {sorted(set(v))} (all <= 8)")

    # ---------------- isometries
    print("\nisometries")
    iso_tasks, iso_meta = [], {}
    for br in ("Wa2", "Wb2", "U112"):
        for r in branches[br]:
            if not r.get("isometry"):
                continue
            U = read_matrix(HERE / br / r["isometry"])
            src, dst = r["isometry_from"], r["isometry_to"]       # U G_from U^T = G_to
            Gf = published_gram(src) if src.startswith("L112.") else grams[src]
            Gt = published_gram(dst) if dst.startswith("L112.") else grams[dst]
            iso_tasks.append((r["id"], U, Gf, Gt)); iso_meta[r["id"]] = (src, dst, r["isometry"])
    for key, good, d in pool.map(job_iso, iso_tasks):
        src, dst, f = iso_meta[key]
        if ok(good and d in (1, -1), f"{key}: {f}: U G({src}) U^T = G({dst}), det U = {d}"):
            note(key, "isometry")
    listed = read_tsv(HERE / "isometries.tsv")
    used = {(br, r["isometry"], r["isometry_from"], r["isometry_to"]) for br in ("Wa2", "Wb2", "U112") for r in branches[br] if r.get("isometry")}
    ok({(r["branch"], r["file"], r["from"], r["to"]) for r in listed} == used,
       f"isometries.tsv lists exactly the {len(used)} isometries used by the tables, with the same direction")
    hok = True
    for r in listed:
        for end, h in ((r["from"], r["gram_from_sha256"]), (r["to"], r["gram_to_sha256"])):
            G = read_matrix(ROOT / "lattices" / end / "gram.txt") if end.startswith("L112.") else grams[end]
            if gram_sha256(G) != h:
                hok = False; ok(False, f"isometries.tsv: hash of the Gram matrix of {end}")
    ok(hok, f"isometries.tsv: the {2 * len(listed)} Gram hashes (canonical text) match the Gram matrices used")

    # ---------------- negative controls: the checks above can fail
    print("\nnegative controls (each must be False)")
    U = read_matrix(HERE / "U112/isometry/cand-06-40.txt.gz")
    bad1 = mul(mul(U, grams["U112:39"]), T(U)) == grams["U112:8"]
    ok(not bad1, f"the isometry cand-06-40 applied to the wrong pair (39 -> 8): equal = {bad1}")
    bad2 = grams["U112:18"] == grams["U112:41"]
    ok(not bad2, f"the identity is not an isometry 41 -> 18 (G_18 = G_41: {bad2}); the stored U is needed")
    w = wvec["U112:6"]
    ok(norm(w, grams["U112:40"]) != 8, f"the sieve vector of 6 read in the Gram of its partner 40 without U has norm {norm(w, grams['U112:40'])}, not 8")
    G = [r[:] for r in grams["Wa2:7"]]; G[0][0] += 1
    sym, even, pd, d = gram_props(G)
    ok(not (even and d == 1), f"a perturbed Gram (Wa2:7 with G[0][0] + 1): even {even}, det = 1 {d == 1}")

    # ---------------- links to the published lattices
    print("\nlinks to lattices/")
    for r in branches["Wb2"]:
        if r["disposition"] == "extremal" and r["target"].startswith("L112."):
            Z = read_matrix(CON / f"{r['target']}-basis.txt")
            same = rref_mod(Z) == lag[f"class {r['index']}"]
            if ok(same, f"{r['id']}: Lagrangian = that of construction/W_b2/{r['target']}-basis.txt (same lattice in B0 _|_ B0)"):
                note(r["id"], "link")
    for r in branches["U112"]:
        if r["disposition"] == "extremal":
            same = published_gram(r["target"], "candidate-18-gram.txt") == grams[r["id"]]
            if ok(same, f"{r['id']}: Gram = lattices/{r['target']}/candidate-18-gram.txt (check/check.py relates it to gram.txt)"):
                note(r["id"], "link")
    for r in branches["Wa2"]:
        if r["disposition"] == "extremal" and "isometry" in evidence.get(r["id"], ()):
            note(r["id"], "link")

    # ---------------- accounting
    print("\naccounting")
    allids = []
    expected = {"Wa2": 8, "Wb2": 231, "U112": 92}
    for br, rows in branches.items():
        ids = [r["id"] for r in rows]
        allids += ids
        ok(all(i.startswith(br + ":") for i in ids), f"{br}: every identifier carries the branch prefix '{br}:'")
        ok(len(ids) == len(set(ids)), f"{br}: no index has two dispositions")
        if br in expected:
            idx = sorted(int(r["index"]) for r in rows)
            ok(idx == list(range(expected[br])), f"{br}: the indices are exactly 0..{expected[br] - 1}")
    ok(len(allids) == len(set(allids)), "no identifier appears in two branches")
    need = {"extremal": {"gram", "link"}, "excluded": {"gram", "witness"}, "isometric": {"gram", "isometry"}}
    counts = {}
    for br, rows in branches.items():
        for r in rows:
            dsp = r["disposition"]
            req = need.get(dsp)
            if req is None:
                ok(False, f"{r['id']}: unknown disposition {dsp}"); continue
            missing = req - evidence.get(r["id"], set())
            if missing:
                ok(False, f"{r['id']}: disposition {dsp} without checked {sorted(missing)}")
            if dsp == "isometric":
                tgt = r["target"]
                t_row = next((x for x in rows if x["id"] == tgt), None)
                if not (t_row and t_row["disposition"] in ("extremal",) and tgt != r["id"]
                        and {r["isometry_to"], r["isometry_from"]} == {r["id"], tgt}):
                    ok(False, f"{r['id']}: isometric target {tgt} is not a kept candidate of the same branch")
            counts.setdefault(br, {}).setdefault(dsp, 0)
            counts[br][dsp] += 1
    for br in branches:
        print(f"  {br}: " + ", ".join(f"{k} {v}" for k, v in sorted(counts[br].items())))
    lat = {}
    for br in ("Wa2", "Wb2", "U112"):
        for r in branches[br]:
            if r["disposition"] in ("extremal",):
                lat.setdefault(r["target"], []).append(r["id"])
            if r["disposition"] == "isometric":
                tgt = next(x for x in branches[br] if x["id"] == r["target"])["target"]
                lat.setdefault(tgt, []).append(r["id"])
    ok(sorted(lat) == [f"L112.{k:02d}" for k in range(1, 16)], f"the kept candidates are the 15 lattices L112.01..L112.15 ({len(lat)} found)")
    want = {"Wa2": {"extremal": 2, "excluded": 6}, "Wb2": {"extremal": 12, "isometric": 6, "excluded": 213},
            "U112": {"excluded": 90, "isometric": 1, "extremal": 1}}
    for br, w in want.items():
        ok(counts[br] == w, f"{br}: counts {counts[br]} = README table {w}")
    ok(len(types) == 12 and len({t['type'] for t in types}) == 12, f"types.tsv lists the 12 QS-module types ({len(types)})")
    for t in types:
        if t["branch"] in ("Wa2", "Wb2", "U112", "other"):
            ids = [r["id"] for r in branches[t["branch"]] if r.get("type", t["type"]) == t["type"]]
            if t["candidates"] not in ("-", ""):
                ok(len(ids) == int(t["candidates"]), f"type {t['type']}: {len(ids)} candidates listed = {t['candidates']}")
    pool.shutdown()
    print(f"\n[{time.time() - T0:.0f} s]")
    if FAILED:
        print(f"{len(FAILED)} FAILED")
        sys.exit(1)
    print("ALL CANDIDATES ACCOUNTED FOR")


if __name__ == "__main__":
    main()
