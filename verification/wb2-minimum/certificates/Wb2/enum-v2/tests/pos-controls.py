#!/usr/bin/env python3
"""Positive controls for mode N and for a case (i) closest-vector search at radius 232 (standard library only).

Usage: python3 -I pos-controls.py <enum-binary> <scratch-dir> [timeout-seconds per run, default 600]

All data come from inputs/b0.json (b = Gram of B0, NN = basis of M', Up with b Up NN = 29 I, Um and GT = Um b Um^T,
a reduced basis of B0).  Sixteen rows of Um have b-norm 98 (the minimum of B0 in the recorded T table).

N control.  For a row x of Um with b(x) = 98, the lattice M'' = M' + Z x (index 29 over M', inside B0) has the
integral Gram matrix B b B^T for the basis B built below.  It contains x, so mode N must report a hit at R = 232
and at R = 98; at R = 97 a hit would mean a vector of B0 shorter than 98.  The real N run used M' itself, where no
hit exists (minimum >= 233); this control shows that the same code path on a 56-dimensional lattice of the same
family finds a vector when there is one.

C control, case (i) style.  For two rows x_i, x_j of b-norm 98, the coset x + M' with x = x_i +- x_j contains x,
b(x) = 196 +- 2 GT_ij.  We choose b(x) in (116, 232] and check with mode C that the coset has no vector of norm
<= 116 (so its class is not in the T table, as for the case (i) targets of the proof); then the search at radius 232
must hit with 116 < hit <= b(x).  The input file and GSO are the recorded ones (inputs/Mprime.in, gso-cvp.txt).

The GSO for the N control is computed by the binary from the new Gram matrix (no error-lemma check was made for it);
these runs are controls, not part of a proof.
"""
import json, os, subprocess, sys, time
from fractions import Fraction
from pathlib import Path

BIN, SCR = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
TMO = int(sys.argv[3]) if len(sys.argv) > 3 else 600
WB2 = Path(__file__).resolve().parents[2]
INP = WB2 / "inputs"
SCR.mkdir(parents=True, exist_ok=True)
d = json.loads((INP / "b0.json").read_text())
b, NN, Up, Um, GT = d["b"], d["NN"], d["Up"], d["Um"], d["GT"]
n = 56
FAILS = []
T0 = time.time()


def check(name, cond, msg):
    print(f"{'PASS' if cond else 'FAIL'} {name} {msg}  [{time.time() - T0:.0f} s]", flush=True)
    if not cond:
        FAILS.append(name)


def vm(v, M):
    return [sum(v[i] * M[i][j] for i in range(len(v))) for j in range(len(M[0]))]


def qb(x):
    bx = vm(x, b)
    return sum(a * c for a, c in zip(bx, x))


def run(args, env=None, timeout=TMO):
    e = {k: v for k, v in os.environ.items() if k not in ("EEUL_GSO",)}
    e.update(env or {})
    t = time.time()
    try:
        r = subprocess.run([str(BIN)] + [str(a) for a in args], capture_output=True, text=True, env=e, timeout=timeout)
        return r, time.time() - t
    except subprocess.TimeoutExpired:
        return None, time.time() - t


bUp = [[sum(b[i][k] * Up[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
assert all(sum(bUp[i][k] * NN[k][j] for k in range(n)) == 29 * (i == j) for i in range(n) for j in range(n)), "b Up NN != 29 I"
short = [i for i in range(n) if GT[i][i] == 98]
assert all(qb(Um[i]) == 98 for i in short)
print(f"rows of Um of b-norm 98: {short}")

# ---------------- N control
x = Um[short[0]]
a = vm(x, bUp)  # 29 * (coordinates of x in the basis NN)
i0 = next(i for i in range(n) if a[i] % 29)
s = pow(a[i0], -1, 29)
w = [(s * ai) % 29 for ai in a]
assert w[i0] == 1
vb = vm(w, NN)
assert all(c % 29 == 0 for c in vb)
vb = [c // 29 for c in vb]           # v NN, v = w/29 in NN coordinates: an integral vector of B0
B = [NN[j] for j in range(n) if j != i0] + [vb]
Gp = [[sum(r1[k] * c for k, c in enumerate(vm(r2, b))) for r2 in B] for r1 in B]
assert all(Gp[i][j] == Gp[j][i] for i in range(n) for j in range(n))
# x lies in the new lattice: x = (s^-1 mod 29) v NN + integral combination of the rows of NN
si = pow(s, -1, 29)
rest = [Fraction(xa - si * va) for xa, va in zip(x, vb)]
coef = [sum(rest[k] * Fraction(bUp[k][j], 29) for k in range(n)) for j in range(n)]
assert all(c.denominator == 1 for c in coef), "x not in M' + Z v"
inp = SCR / "Mpp.in"
inp.write_text(f"{n}\n" + "\n".join(" ".join(map(str, r)) for r in Gp) + "\n")
print(f"N control lattice M' + Z x (x = row {short[0]} of Um, b(x) = 98): basis = rows of NN except {i0}, plus v NN; "
      f"max |G''| = {max(abs(c) for r in Gp for c in r)}")
for R, expect in ((232, "hit"), (98, "hit"), (97, "no hit expected if min B0 = 98")):
    r, dt = run(["N", inp, R])
    if r is None:
        check("N-control", False, f"R={R}: timeout after {TMO} s")
        continue
    line = r.stdout.strip(); hit = int(line.split()[2].split("=")[1])
    ok = (r.returncode == 0) and ((1 <= hit <= R) if expect == "hit" else hit == -1)
    check("N-control", ok, f"R={R}: '{line}' ({dt:.0f} s wall; expected {expect})")

# ---------------- C control, case (i) style, radius 232
cands = []
for p in range(len(short)):
    for q in range(p + 1, len(short)):
        i, j = short[p], short[q]
        for sg in (1, -1):
            nb = 196 + 2 * sg * GT[i][j]
            if 116 < nb <= 232:
                cands.append((-nb, i, j, sg))
cands.sort()
cin = INP / "Mprime.in"; gso = {"EEUL_GSO": str(INP / "gso-cvp.txt")}


def target_line(key, r2, t):
    tau = [Fraction(c, 29) for c in vm(t, bUp)]  # t NN^-1 = t b Up / 29
    return f"{key} {r2} " + " ".join(repr(float(c)) for c in tau) + " " + " ".join(map(str, t)) + "\n"


def C_run(tag, line):
    tg, out, pj = SCR / f"{tag}.tg", SCR / f"{tag}.out", SCR / f"{tag}.json"
    for p in (out, Path(str(out) + ".id"), pj):
        if p.exists():
            p.unlink()
    tg.write_text(line)
    r, dt = run(["C", cin, tg, out, pj], env=gso)
    if r is None:
        return None, dt, None
    return out.read_text().split(), dt, json.loads(pj.read_text())


done = 0
for nb, i, j, sg in cands[:6]:
    nb = -nb
    t = [xi + sg * xj for xi, xj in zip(Um[i], Um[j])]
    assert qb(t) == nb
    key = f"{i}{'+' if sg > 0 else '-'}{j}"
    o116, dt116, _ = C_run(f"ci-{i}-{j}-116", target_line(key, 116, t))
    if o116 is None or o116[2] != "-1":
        print(f"     coset of x_{i} {'+' if sg > 0 else '-'} x_{j}: radius 116 -> {o116 and o116[2]} ({dt116:.0f} s); class in the table range, skipped")
        continue
    print(f"     coset of x = x_{i} {'+' if sg > 0 else '-'} x_{j}, b(x) = {nb}: radius 116 -> no hit ({o116[3]} nodes, {dt116:.0f} s), so its minimum is > 116")
    o, dt, pj = C_run(f"ci-{i}-{j}-232", target_line(key, 232, t))
    if o is None:
        check("C-control-232", False, f"radius 232: timeout after {TMO} s")
        continue
    hit = int(o[2])
    check("C-control-232", 116 < hit <= nb and pj["state"] == "finished" and pj["stopped_at_hit"] is True,
          f"radius 232: '{' '.join(o[:4])}' ({dt:.0f} s): hit {hit} in (116, {nb}], progress state finished, stopped_at_hit")
    o2, dt2, _ = C_run(f"ci-{i}-{j}-tight", target_line(key, hit - 1, t))
    if o2 is not None:
        print(f"     same coset at radius {hit - 1}: '{' '.join(o2[:4])}' ({dt2:.0f} s)" + ("" if o2[2] == "-1" else "  (a shorter vector exists; the search at 232 stops at the first hit, not the closest)"))
    done += 1
    if done >= 2:
        break
check("C-control-count", done >= 1, f"{done} case (i)-style controls at radius 232 completed")
print("ALL PASS" if not FAILS else f"FAILED: {FAILS}")
sys.exit(1 if FAILS else 0)
