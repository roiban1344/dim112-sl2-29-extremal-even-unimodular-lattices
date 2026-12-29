#!/usr/bin/env python3
"""Regression and robustness tests of enum-v2 against the recorded binary (Python 3 standard library only).

Usage: python3 -I compare.py <old-binary> <new-binary> <scratch-dir>

<old-binary> is recorded/enum/2026-10-22-sl29-enum.c built with the recorded flags (the release asset assets/enum/enum,
sha256 dc9354d3...), <new-binary> is enum-v2/enum.c built with the same flags.  Outputs go to <scratch-dir>.  The
recorded C targets of L112.07 (release asset assets/runs/cvp/L112.07.tg) and its recorded output
(recorded/cvp/L112.07.out) are read; if the assets are missing, those tests are skipped.

Sections
  S1  mode D: both binaries print byte-identical GSO dumps for inputs/T116.in and inputs/Mprime.in, equal to the
      recorded inputs/gso-*.txt.
  S2  small lattices: E8 (T with K = 1, 3 and a split J = 3), random 7-dimensional lattices (T and N against an
      exact rational Fincke-Pohst enumeration), random 6-dimensional cosets (C against the same).  Old and new outputs are compared: T byte for
      byte, N and C line by line except the time column.
  S3  real inputs, short runs: N on Mprime.in at R = 190, T on T116.in at R = 98 restricted to part 0 of 64,
      C on the first 12 recorded targets of L112.07 (compared also with the node counts of the recorded run),
      all with EEUL_GSO set to the recorded GSO files.
  S4  restart and robustness of the new binary: interrupted T run (kill -9) resumed to a byte-identical output,
      checkpoint of another job / old format / corrupted rejected; interrupted C run with a truncated last line
      resumed to the same output; output of another job rejected; malformed target lines and bad arguments
      rejected (the old binary is run on the same malformed inputs to record its behaviour).
"""
import hashlib, itertools, json, os, random, signal, subprocess, sys, time
from fractions import Fraction
from math import isqrt
from pathlib import Path

OLD, NEW, SCR = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), Path(sys.argv[3]).resolve()
HERE = Path(__file__).resolve().parent
WB2 = HERE.parents[1]
INP = WB2 / "inputs"
SCR.mkdir(parents=True, exist_ok=True)
FAILS = []
T_START = time.time()


def show(p):
    p = str(p)
    for a, b in ((str(SCR), "<scratch>"), (str(WB2), "Wb2")):
        p = p.replace(a, b)
    return p


def check(name, cond, msg=""):
    print(f"{'PASS' if cond else 'FAIL'} {name} {msg}  [{time.time() - T_START:.0f} s]", flush=True)
    if not cond:
        FAILS.append(name)


def run(binary, args, env=None, timeout=900):
    e = {k: v for k, v in os.environ.items() if k not in ("EEUL_GSO", "EEUL_CKPT_INTERVAL")}
    e.update(env or {})
    return subprocess.run([str(binary)] + [str(a) for a in args], capture_output=True, text=True, env=e, timeout=timeout)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def fresh(*ps):
    for p in ps:
        for q in (Path(p), Path(str(p) + ".id"), Path(str(p) + ".tmp")):
            if q.exists():
                q.unlink()


def write_T_input(path, G, P):
    with open(path, "w") as f:
        f.write(f"{len(G)}\n")
        for r in list(G) + list(P):
            f.write(" ".join(str(int(x)) for x in r) + "\n")


def write_C_input(path, GN, N, b):
    with open(path, "w") as f:
        f.write(f"{len(GN)}\n")
        for M in (GN, N, b):
            for r in M:
                f.write(" ".join(str(int(x)) for x in r) + "\n")


def mat_mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def transpose(A):
    return [list(r) for r in zip(*A)]


def inverse(A):
    n = len(A)
    M = [[Fraction(x) for x in r] + [Fraction(int(i == j)) for j in range(n)] for i, r in enumerate(A)]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c] != 0)
        M[c], M[p] = M[p], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[c])]
    return [r[n:] for r in M]


def det(A):
    n = len(A); M = [[Fraction(x) for x in r] for r in A]; d = Fraction(1)
    for c in range(n):
        p = next((i for i in range(c, n) if M[i][c] != 0), None)
        if p is None:
            return 0
        if p != c:
            M[c], M[p] = M[p], M[c]; d = -d
        d *= M[c][c]
        for i in range(c + 1, n):
            f = M[i][c] / M[c][c]
            M[i] = [a - f * b for a, b in zip(M[i], M[c])]
    return d


def qf(G, v):
    return sum(v[i] * G[i][j] * v[j] for i in range(len(v)) for j in range(len(v)))


def code(v, P):
    return sum(((sum(v[i] * P[i][c] for i in range(len(v)))) % 29) * 29 ** c for c in range(8))


def exact_points(G, R, shift=None):
    """all integer y with q_G(y + shift) <= R, by an exact Fincke-Pohst recursion in rational arithmetic
    (independent of the enumerator: exact LDL^T, every candidate tested exactly; floats only to bracket ranges)"""
    n = len(G); shift = [Fraction(0)] * n if shift is None else [Fraction(x) for x in shift]
    m = [[Fraction(0)] * n for _ in range(n)]; r = [Fraction(0)] * n
    for i in range(n):
        for j in range(i):
            m[i][j] = (Fraction(G[i][j]) - sum(m[j][k] * m[i][k] * r[k] for k in range(j))) / r[j]
        r[i] = Fraction(G[i][i]) - sum(m[i][k] ** 2 * r[k] for k in range(i))
        assert r[i] > 0
    out, y = [], [0] * n

    def rec(k, rem):
        if k < 0:
            out.append(tuple(y)); return
        u = shift[k] + sum((y[i] + shift[i]) * m[i][k] for i in range(k + 1, n))
        s = (float(rem / r[k])) ** 0.5
        for v in range(int(-float(u) - s) - 2, int(-float(u) + s) + 3):
            t = r[k] * (v + u) ** 2
            if t <= rem:
                y[k] = v; rec(k - 1, rem - t)
        y[k] = 0
    rec(n - 1, Fraction(R))
    return out


def read_bin(p):
    b = Path(p).read_bytes()
    w = [int.from_bytes(b[i:i + 8], "little") for i in range(0, len(b), 8)]
    return [(x >> 8, x & 255) for x in w]


def neg_code(c):
    return sum(((-((c // 29 ** j) % 29)) % 29) * 29 ** j for j in range(8))


def T_run(binary, inp, tag, R, K, j=0, J=1, env=None):
    out, prog, ck = SCR / f"{tag}.bin", SCR / f"{tag}.json", SCR / f"{tag}.ckpt"
    fresh(out, ck, prog)
    r = run(binary, ["T", inp, out, prog, ck, R, K, j, J, "x"], env=env)
    return r, out, ck, prog


def strip_secs(lines):
    return [" ".join(l.split()[:4]) for l in lines]


# ---------------------------------------------------------------- S1
print("== S1 mode D")
for inp, g in (("T116.in", "gso-T116.txt"), ("Mprime.in", "gso-cvp.txt")):
    a, b = run(OLD, ["D", INP / inp]), run(NEW, ["D", INP / inp])
    check("S1", a.returncode == b.returncode == 0 and a.stdout == b.stdout == (INP / g).read_text(),
          f"D {inp}: old == new == {g} byte for byte (sha256 {hashlib.sha256(b.stdout.encode()).hexdigest()[:16]})")

# ---------------------------------------------------------------- S2
print("== S2 small lattices")
E8 = [[2, -1, 0, 0, 0, 0, 0, 0], [-1, 2, -1, 0, 0, 0, 0, 0], [0, -1, 2, -1, 0, 0, 0, -1], [0, 0, -1, 2, -1, 0, 0, 0],
      [0, 0, 0, -1, 2, -1, 0, 0], [0, 0, 0, 0, -1, 2, -1, 0], [0, 0, 0, 0, 0, -1, 2, 0], [0, 0, -1, 0, 0, 0, 0, 2]]
I8 = [[int(i == j) for j in range(8)] for i in range(8)]
write_T_input(SCR / "e8.in", E8, I8)
for K in (1, 3):
    ro, oo, _, _ = T_run(OLD, SCR / "e8.in", f"e8-{K}-old", 6, K)
    rn, on, ckn, pn = T_run(NEW, SCR / "e8.in", f"e8-{K}-new", 6, K)
    recs = read_bin(on); cnt = {}
    for _, m in recs:
        cnt[m] = cnt.get(m, 0) + 2
    check("S2-E8", ro.returncode == rn.returncode == 0 and oo.read_bytes() == on.read_bytes() and cnt == {2: 240, 4: 2160, 6: 6720}
          and json.loads(pn.read_text())["state"] == "finished",
          f"K={K}: .bin old == new ({len(recs)} records), counts {cnt}")
tot_o = tot_n = 0
for j in range(3):
    ro, oo, cko, _ = T_run(OLD, SCR / "e8.in", f"e8s-{j}-old", 6, 3, j, 3)
    rn, on, ckn, _ = T_run(NEW, SCR / "e8.in", f"e8s-{j}-new", 6, 3, j, 3)
    tot_o += len(read_bin(oo)); tot_n += len(read_bin(on))
    same = oo.read_bytes() == on.read_bytes() and cko.read_text().split("\n")[0] == ckn.read_text().split("\n")[0]
    check("S2-E8-split", same, f"part {j}/3: .bin and checkpoint line 1 old == new")
check("S2-E8-split", 2 * tot_o == 2 * tot_n == 9120, f"union of 3 parts: {2 * tot_n} vectors (expected 9120)")

rng = random.Random(20261025)
for trial in range(4):
    while True:
        A = [[rng.randint(-3, 3) for _ in range(7)] for _ in range(7)]
        if det(A) != 0:
            break
    G = mat_mul(A, transpose(A)); P = [[rng.randint(0, 28) for _ in range(8)] for _ in range(7)]
    R = 30
    write_T_input(SCR / f"rnd{trial}.in", G, P)
    ro, oo, _, _ = T_run(OLD, SCR / f"rnd{trial}.in", f"rnd{trial}-old", R, 2)
    rn, on, _, _ = T_run(NEW, SCR / f"rnd{trial}.in", f"rnd{trial}-new", R, 2)
    brute = sorted((code(v, P), qf(G, v)) for v in exact_points(G, R) if any(v) and qf(G, v) <= R)
    mine = read_bin(on)
    both = sorted(mine + [(neg_code(c), m) for c, m in mine])
    check("S2-rand-T", ro.returncode == rn.returncode == 0 and oo.read_bytes() == on.read_bytes() and both == brute,
          f"7-dim #{trial}: old == new byte for byte, 2x{len(mine)} == exact enumeration {len(brute)}")
    mn = min(m for _, m in brute) if brute else None
    for RN in ([mn - 1, mn] if mn else [R]):
        a, b = run(OLD, ["N", SCR / f"rnd{trial}.in", RN]), run(NEW, ["N", SCR / f"rnd{trial}.in", RN])
        ha = a.stdout.split()[:4]; hb = b.stdout.split()[:4]
        hit = int(hb[2].split("=")[1])
        ok = (hit == -1) if RN < mn else (mn <= hit <= RN)
        check("S2-rand-N", a.returncode == b.returncode == 0 and ha == hb and ok, f"7-dim #{trial} R={RN}: '{' '.join(hb[:3])}' old == new, exact min {mn}")

for trial in range(5):
    while True:
        A = [[rng.randint(-3, 3) for _ in range(6)] for _ in range(6)]
        if det(A) != 0:
            break
    bq = mat_mul(A, transpose(A))
    while True:
        N = [[rng.randint(-2, 2) for _ in range(6)] for _ in range(6)]
        if det(N) != 0:
            break
    t = [rng.randint(-5, 5) for _ in range(6)]
    GN = mat_mul(mat_mul(N, bq), transpose(N))
    Ni = inverse(N)
    tau = [sum(Fraction(t[i]) * Ni[i][j] for i in range(6)) for j in range(6)]
    # reference: exact enumeration of q_GN(y + tau) <= r2, norms recomputed as b(t + y N)
    def cmin(r2):
        vals = [qf(bq, [t[j] + sum(yv[i] * N[i][j] for i in range(6)) for j in range(6)]) for yv in exact_points(GN, r2, tau)]
        return min(vals) if vals else None
    best = cmin(60)
    if best is None:
        best = cmin(400)
    write_C_input(SCR / "c.in", GN, N, bq)
    for r2 in (best - 1, best, best + 3):
        lines = f"k{trial}a {r2} " + " ".join(repr(float(a)) for a in tau) + " " + " ".join(map(str, t)) + "\n"
        (SCR / "c.tg").write_text(lines)
        outs = {}
        for nm, bn in (("old", OLD), ("new", NEW)):
            fresh(SCR / f"c-{nm}.out", SCR / f"c-{nm}.json")
            r = run(bn, ["C", SCR / "c.in", SCR / "c.tg", SCR / f"c-{nm}.out", SCR / f"c-{nm}.json"])
            outs[nm] = (r.returncode, (SCR / f"c-{nm}.out").read_text().splitlines())
        hit = int(outs["new"][1][0].split()[2])
        ok = (hit == -1) if r2 < best else (best <= hit <= r2)
        fin = json.loads((SCR / "c-new.json").read_text())["state"] == "finished"
        check("S2-rand-C", outs["old"][0] == outs["new"][0] == 0 and strip_secs(outs["old"][1]) == strip_secs(outs["new"][1]) and ok and fin,
              f"6-dim coset #{trial} r2={r2}: '{strip_secs(outs['new'][1])[0]}' old == new, exact min {best}, finished")

# ---------------------------------------------------------------- S3
print("== S3 real inputs, short runs")
gT, gC = {"EEUL_GSO": str(INP / "gso-T116.txt")}, {"EEUL_GSO": str(INP / "gso-cvp.txt")}
a, b = run(OLD, ["N", INP / "Mprime.in", 190], env=gC), run(NEW, ["N", INP / "Mprime.in", 190], env=gC)
check("S3-N", a.returncode == b.returncode == 0 and a.stdout.split()[:4] == b.stdout.split()[:4],
      f"N Mprime.in R=190: old '{' '.join(a.stdout.split()[:4])}', new '{' '.join(b.stdout.split()[:4])}'")
print("     new stderr: " + show(b.stderr.strip()).replace("\n", " | "))
ro, oo, cko, _ = T_run(OLD, INP / "T116.in", "t98-old", 98, 8, 0, 64, env=gT)
rn, on, ckn, pn = T_run(NEW, INP / "T116.in", "t98-new", 98, 8, 0, 64, env=gT)
l1o, l1n = cko.read_text().split("\n")[0], ckn.read_text().split("\n")[0]
check("S3-T", ro.returncode == rn.returncode == 0 and oo.read_bytes() == on.read_bytes() and l1o == l1n,
      f"T T116.in R=98 K=8 part 0/64: .bin old == new ({len(read_bin(on))} records, sha256 {sha(on)[:16]}), checkpoint line 1 '{l1n}'")
print("     new stderr: " + show(rn.stderr.strip()).replace("\n", " | "))
print("     new checkpoint line 2: " + ckn.read_text().split("\n")[1])
T98_LOG = rn.stderr

rec_tg, rec_out = WB2 / "assets/runs/cvp/L112.07.tg", WB2 / "recorded/cvp/L112.07.out"
NC = 12
if rec_tg.exists():
    tl = rec_tg.read_text().splitlines()[:NC]
    (SCR / "c12.tg").write_text("\n".join(tl) + "\n")
    outs = {}
    for nm, bn in (("old", OLD), ("new", NEW)):
        fresh(SCR / f"c12-{nm}.out", SCR / f"c12-{nm}.json")
        r = run(bn, ["C", INP / "Mprime.in", SCR / "c12.tg", SCR / f"c12-{nm}.out", SCR / f"c12-{nm}.json"], env=gC)
        outs[nm] = (r.returncode, strip_secs((SCR / f"c12-{nm}.out").read_text().splitlines()), r.stderr)
    recl = strip_secs(rec_out.read_text().splitlines()[:NC])
    pj = json.loads((SCR / "c12-new.json").read_text())
    check("S3-C", outs["old"][0] == outs["new"][0] == 0 and outs["old"][1] == outs["new"][1] == recl
          and pj["state"] == "finished" and pj["done"] == NC and pj["stopped_at_hit"] is False,
          f"C first {NC} targets of L112.07: key, radius, hit, nodes identical for old, new and the recorded run")
    print("     first line: " + outs["new"][1][0] + " | new stderr: " + show(outs["new"][2].strip()).replace("\n", " | "))
else:
    print("SKIP S3-C (release assets not found: run code/verify/fetch.sh)")

# ---------------------------------------------------------------- S4
print("== S4 restart and robustness (new binary)")
# T: interrupted run, resumed
tag = "t98-int"
out, prog, ck = SCR / f"{tag}.bin", SCR / f"{tag}.json", SCR / f"{tag}.ckpt"
fresh(out, ck, prog)
args = [str(NEW), "T", INP / "T116.in", out, prog, ck, 98, 8, 0, 64, "x"]
env = dict(os.environ, EEUL_GSO=str(INP / "gso-T116.txt"), EEUL_CKPT_INTERVAL="1")
p = subprocess.Popen([str(a) for a in args], env=env, stderr=subprocess.PIPE, text=True)
deadline = time.time() + 600
while time.time() < deadline and p.poll() is None:
    time.sleep(0.5)
    if ck.exists() and int(ck.read_text().split()[0]) > 0 and out.stat().st_size > 0:
        time.sleep(3)
        break
killed = p.poll() is None
if killed:
    p.send_signal(signal.SIGKILL); p.wait()
ck_at_kill = ck.read_text().split("\n")[0] if ck.exists() else ""
size_at_kill = out.stat().st_size
r = subprocess.run([str(a) for a in args], env=env, capture_output=True, text=True, timeout=900)
resumed = [l for l in r.stderr.splitlines() if l.startswith("T:") and "resume" in l]
check("S4-T-restart", killed and r.returncode == 0 and out.read_bytes() == on.read_bytes()
      and ck.read_text().split("\n")[0].split()[:4] == l1n.split()[:4],
      f"killed (SIGKILL) with checkpoint '{ck_at_kill}', output {size_at_kill} bytes; resumed ({show(resumed[0]) if resumed else '?'}); "
      f"output == uninterrupted run byte for byte")
# checkpoint of another job (R = 97 instead of 98)
r = run(NEW, ["T", INP / "T116.in", out, prog, ck, 97, 8, 0, 64, "x"], env=gT)
check("S4-T-otherjob", r.returncode == 2 and "another job" in r.stderr, show(r.stderr.strip().splitlines()[0]))
# old-format checkpoint (one line) and corrupted line 1
good = ck.read_text()
ck.write_text(good.split("\n")[0] + "\n")
r = run(NEW, ["T", INP / "T116.in", out, prog, ck, 98, 8, 0, 64, "x"], env=gT)
check("S4-T-oldckpt", r.returncode == 2 and "line 2" in r.stderr, r.stderr.strip().splitlines()[-1])
ck.write_text(" ".join(good.split("\n")[0].split()[:5]) + "\n" + good.split("\n")[1] + "\n")
r = run(NEW, ["T", INP / "T116.in", out, prog, ck, 98, 8, 0, 64, "x"], env=gT)
check("S4-T-badckpt", r.returncode == 2 and "6 integer fields" in r.stderr, r.stderr.strip().splitlines()[-1])
ck.write_text(good)

# C: interrupted run with a truncated last line, resumed
if rec_tg.exists():
    co, cj = SCR / "c12-int.out", SCR / "c12-int.json"
    fresh(co, cj)
    args = [str(NEW), "C", str(INP / "Mprime.in"), str(SCR / "c12.tg"), str(co), str(cj)]
    env = dict(os.environ, EEUL_GSO=str(INP / "gso-cvp.txt"))
    p = subprocess.Popen(args, env=env, stderr=subprocess.DEVNULL)
    while p.poll() is None and (not co.exists() or len(co.read_text().splitlines()) < 4):
        time.sleep(0.2)
    p.send_signal(signal.SIGKILL); p.wait()
    nl = len(co.read_text().splitlines())
    with open(co, "a") as f:
        f.write("12345 12")  # a truncated line, as after a crash during a write
    r = subprocess.run(args, env=env, capture_output=True, text=True, timeout=900)
    pj = json.loads(cj.read_text())
    check("S4-C-restart", r.returncode == 0 and strip_secs(co.read_text().splitlines()) == outs["new"][1] and pj["state"] == "finished"
          and "dropping a truncated last output line" in r.stderr,
          f"killed after {nl} lines, truncated line appended; resumed: '{[l for l in r.stderr.splitlines() if 'already done' in l][0].split(', ')[-1]}', output == uninterrupted")
    # output of another job: the same output with a different target file
    (SCR / "c11.tg").write_text("\n".join(tl[:11]) + "\n")
    lines = co.read_text().splitlines()
    co.write_text("\n".join(lines[:3]) + "\n")
    r = run(NEW, ["C", INP / "Mprime.in", SCR / "c11.tg", co, cj], env=gC)
    check("S4-C-otherjob", r.returncode == 2 and "another job" in r.stderr, show(r.stderr.strip().splitlines()[-3]))
    # an output line that does not match its target
    co.write_text("\n".join([lines[1], lines[0]]) + "\n")
    r = run(NEW, ["C", INP / "Mprime.in", SCR / "c12.tg", co, cj], env=gC)
    check("S4-C-mismatch", r.returncode == 2 and "does not match" in r.stderr, r.stderr.strip().splitlines()[-1])

# malformed target lines: old binary vs new binary (small 6-dim instance from S2)
base = (SCR / "c.tg").read_text().splitlines()[0].split()
good_line = " ".join(base)
bad_cases = {
    "tau with junk": " ".join(base[:3] + ["0.5x"] + base[4:]),
    "missing token": " ".join(base[:-1]),
    "extra token": good_line + " 7",
    "negative radius": " ".join([base[0], "-3"] + base[2:]),
}
for nm, bad in bad_cases.items():
    for i, bn in enumerate((OLD, NEW)):
        tg = SCR / "bad.tg"; tg.write_text(good_line.replace(base[0], "first", 1) + "\n" + bad + "\n" + good_line.replace(base[0], "third", 1) + "\n")
        o = SCR / f"bad-{i}.out"; fresh(o, SCR / f"bad-{i}.json")
        r = run(bn, ["C", SCR / "c.in", tg, o, SCR / f"bad-{i}.json"])
        nlines = len(o.read_text().splitlines()) if o.exists() else 0
        if bn == OLD:
            old_desc = f"old: exit {r.returncode}, {nlines} output lines"
        else:
            check("S4-C-malformed", r.returncode == 2 and nlines == 0 and "targets:" in r.stderr,
                  f"{nm}: {old_desc}; new: exit {r.returncode}, {nlines} lines, '{r.stderr.strip().splitlines()[-1]}'")
tg = SCR / "bad.tg"; tg.write_text(good_line + "\n" + good_line.replace(base[0], "second", 1))
o = SCR / "bad-1.out"; fresh(o)
r = run(NEW, ["C", SCR / "c.in", tg, o, SCR / "bad-1.json"])
check("S4-C-nonewline", r.returncode == 2 and "newline" in r.stderr, r.stderr.strip().splitlines()[-1])

# argument validation
(SCR / "n0.in").write_text("0\n")
cases = [("T R=12x", ["T", SCR / "e8.in", SCR / "a.bin", SCR / "a.json", SCR / "a.ckpt", "12x", 3, 0, 1, "x"]),
         ("T R=-1", ["T", SCR / "e8.in", SCR / "a.bin", SCR / "a.json", SCR / "a.ckpt", -1, 3, 0, 1, "x"]),
         ("T K=0", ["T", SCR / "e8.in", SCR / "a.bin", SCR / "a.json", SCR / "a.ckpt", 6, 0, 0, 1, "x"]),
         ("T j=J", ["T", SCR / "e8.in", SCR / "a.bin", SCR / "a.json", SCR / "a.ckpt", 6, 3, 2, 2, "x"]),
         ("N R=-5", ["N", SCR / "e8.in", -5]),
         ("N R=abc", ["N", SCR / "e8.in", "abc"]),
         ("D n=0", ["D", SCR / "n0.in"]),
         ("C n=0", ["C", SCR / "n0.in", SCR / "c.tg", SCR / "a.out", SCR / "a.json"])]
for nm, args in cases:
    for i, bn in enumerate((OLD, NEW)):
        fresh(SCR / "a.bin", SCR / "a.ckpt", SCR / "a.out")
        r = run(bn, args)
        if i == 0:
            old_desc = f"old: exit {r.returncode}" + (f" '{r.stdout.strip()}'" if r.stdout.strip() else "")
        else:
            check("S4-args", r.returncode == 2, f"{nm}: {old_desc}; new: exit {r.returncode} '{r.stderr.strip().splitlines()[-1]}'")

print("\nbinaries: old sha256 " + sha(OLD) + ", new sha256 " + sha(NEW))
print("ALL PASS" if not FAILS else f"FAILED: {FAILS}")
sys.exit(1 if FAILS else 0)
