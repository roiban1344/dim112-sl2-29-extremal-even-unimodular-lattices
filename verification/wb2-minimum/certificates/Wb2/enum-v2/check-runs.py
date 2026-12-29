#!/usr/bin/env python3
"""Check the records of a T/N/C re-run made with enum-v2 (Python 3 standard library only; reads files, runs nothing).

Usage:
  python3 -I check-runs.py --runs DIR [--large DIR] [--bin DIR] [--T-input T116.in] [--T-gso gso-T116.txt] [--R 116]
                           [--K 8] [--J 4] [--prefixes 654262] [--C-input FILE ...] [--C-gso gso-cvp.txt]
                           [--targets 12426] [--control STEM] [--tg-dir DIR] [--control-tg NAME]
                           [--N-log FILE ...] [--N-input FILE] [--N-R 232]
On the re-run in certificates/Wb2/rerun (from certificates/Wb2, with the release assets fetched):
  python3 -I enum-v2/check-runs.py --runs rerun/T116 --bin assets/runs/T116 --T-input inputs/T116.in \
      --T-gso inputs/gso-T116.txt --N-log rerun/logs/n232.log rerun/N232/N232.log --N-input inputs/Mprime.in
  python3 -I enum-v2/check-runs.py --runs rerun/C --tg-dir assets/runs/cvp --C-input inputs/Mprime.in \
      --C-gso inputs/gso-cvp.txt --control cvp-c-control

The file names are those written by enum-v2/verify-a.py: T116-progress-{j}of{J}.json in --runs, T116-{j}of{J}.ckpt and
T116-{j}of{J}.bin in --bin (default: --large), cvp-<tag>-<lattice>.{out,out.id,json} in --runs, and the targets
cvp-<tag>-<lattice>.tg (or <lattice>.tg, and --control-tg for the control) in --tg-dir (default: --runs).  Defaults are the
values of the recorded runs.  Each check prints PASS or FAIL; the last line is ALL PASS or SOME FAIL.

What is checked (the completion marks and run identifiers that the recorded binary did not write):
  T  every part: progress "finished", done = total = expected prefix count; checkpoint line 1 has pidx = total,
     offset = 8 * solutions = size of the .bin, float_only = 0; checkpoint line 2 (run identifier) names enum-v2,
     mode T, the expected R, K, j, J, the sha256 of the T input and of the GSO file, and the prefix count; the
     prefix-sequence hash is the same in all parts.
  C  every target file: the .out has one line per target with the same key and radius, 5 fields, hit = -1 (except
     the control, which must end at its first hit); the progress file says "finished" with done = number of targets
     and the sha256 of the target file, the C input and the GSO file; the .out.id names the same files.
  N  the job log has the result line "N: R=<R> hit=-1", reports the GSO file as read and equal to the GSO computed
     from G, and names the sha256 of the N input.
A PASS means the records are complete and consistent with the named inputs.  It does not show that the enumeration
was complete; that is the visiting theorem of the appendix under its trust assumptions.
"""
import argparse, hashlib, json, re, sys
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--runs", required=True); ap.add_argument("--large"); ap.add_argument("--bin")
ap.add_argument("--T-input"); ap.add_argument("--T-gso"); ap.add_argument("--R", type=int, default=116)
ap.add_argument("--K", type=int, default=8); ap.add_argument("--J", type=int, default=4); ap.add_argument("--prefixes", type=int, default=654262)
ap.add_argument("--T-name", default="T116")
ap.add_argument("--C-input", nargs="*", default=[]); ap.add_argument("--C-gso"); ap.add_argument("--targets", type=int, default=12426)
ap.add_argument("--control", default="cvp-c-control")
ap.add_argument("--tg-dir"); ap.add_argument("--control-tg", default="control-class0.tg")
ap.add_argument("--N-log", nargs="*", default=[]); ap.add_argument("--N-input"); ap.add_argument("--N-R", type=int, default=232)
a = ap.parse_args()
RUNS = Path(a.runs); LARGE = Path(a.large) if a.large else RUNS; BIN = Path(a.bin) if a.bin else LARGE
TG = Path(a.tg_dir) if a.tg_dir else RUNS
ok_all = True


def report(name, ok, msg=""):
    global ok_all
    ok_all &= bool(ok)
    print(f"{'PASS' if ok else 'FAIL'} {name} {msg}", flush=True)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def idfields(line):
    w = line.split()
    return w[:3], dict(x.split("=", 1) for x in w[3:] if "=" in x)


if a.T_input:
    tin, tgso = sha(a.T_input), sha(a.T_gso)
    psha = set()
    for j in range(a.J):
        pj = json.loads((RUNS / f"{a.T_name}-progress-{j}of{a.J}.json").read_text())
        ckl = (LARGE / f"{a.T_name}-{j}of{a.J}.ckpt").read_text().splitlines()
        binf = BIN / f"{a.T_name}-{j}of{a.J}.bin"
        f1 = [int(x) for x in ckl[0].split()]
        head, kv = idfields(ckl[1])
        good = (pj["state"] == "finished" and pj["done_prefix_index"] == pj["total_prefixes"] == a.prefixes
                and len(f1) == 6 and f1[0] == f1[5] == a.prefixes and f1[1] == 8 * f1[2] == binf.stat().st_size and f1[3] == 0
                and pj["solutions"] == f1[2] and pj["float_only"] == 0
                and head[0] == "id" and head[1] == "enum-v2" and kv.get("mode") == "T" and kv.get("R") == str(a.R)
                and kv.get("K") == str(a.K) and kv.get("j") == str(j) and kv.get("J") == str(a.J)
                and kv.get("input_sha256") == tin == pj["input_sha256"] and kv.get("gso_sha256") == tgso == pj["gso_sha256"]
                and kv.get("prefixes") == str(a.prefixes) and kv.get("prefix_sha256") == pj["prefix_sha256"])
        psha.add(kv.get("prefix_sha256"))
        report("T", good, f"part {j}/{a.J}: {f1[2]} solutions, {f1[4]} nodes, prefix_sha256 {str(kv.get('prefix_sha256'))[:16]}")
    report("T-prefixes", len(psha) == 1, "same prefix sequence in all parts")

if a.C_input:
    cin = {sha(p) for p in a.C_input}
    cgso = sha(a.C_gso)
    report("C-input", len(cin) == 1, f"{len(a.C_input)} C input files identical")
    cin = next(iter(cin)); tot = 0
    for idf in sorted(RUNS.glob("cvp-*-*.out.id")):
        stem = idf.name[:-len(".out.id")]; ctrl = stem == a.control
        tg = TG / f"{stem}.tg"
        if not tg.exists():   # targets kept apart, under the name of the lattice (release assets)
            tg = TG / (a.control_tg if ctrl else f"{stem.split('-', 2)[2]}.tg")
        out, pjf, idf = RUNS / f"{stem}.out", RUNS / f"{stem}.json", RUNS / f"{stem}.out.id"
        tl = [l.split()[:2] for l in tg.read_text().splitlines()]
        ol = [l.split() for l in out.read_text().splitlines()]
        pj = json.loads(pjf.read_text())
        head, kv = idfields(idf.read_text().strip())
        good = all(len(o) == 5 and o[:2] == tl[i] for i, o in enumerate(ol)) and len(ol) <= len(tl)
        if ctrl:
            good &= int(ol[-1][2]) >= 0 and all(o[2] == "-1" for o in ol[:-1]) and pj["stopped_at_hit"] is True
        else:
            good &= len(ol) == len(tl) and all(o[2] == "-1" for o in ol) and pj["stopped_at_hit"] is False
            tot += len(tl)
        good &= (pj["state"] == "finished" and pj["done"] == len(ol) and pj["targets"] == len(tl)
                 and pj["targets_sha256"] == sha(tg) == kv.get("targets_sha256") and pj["input_sha256"] == cin == kv.get("input_sha256")
                 and pj["gso_sha256"] == cgso == kv.get("gso_sha256") and head[1] == "enum-v2" and kv.get("mode") == "C")
        report("C", good, f"{stem}: {len(tl)} targets, {len(ol)} lines" + (f" (control, hit {ol[-1][2]} at line {len(ol)})" if ctrl else ""))
    report("C-total", tot == a.targets, f"{tot} targets outside the control (expected {a.targets})")

if a.N_log:
    lg = "".join(Path(f).read_text() for f in a.N_log)   # stderr and stdout may be separate files
    nin = sha(a.N_input)
    good = (re.search(rf"^N: R={a.N_R} hit=-1 nodes=\d+ secs=\d+$", lg, re.M) is not None
            and re.search(r"GSO read from file: .*equal to the GSO computed from G: yes", lg) is not None
            and f"input sha256 {nin}" in lg and "N: enum-v2" in lg)
    report("N", good, f"R={a.N_R}: " + " | ".join(l for l in lg.splitlines() if l.startswith("N: R=")))

print("ALL PASS" if ok_all else "SOME FAIL")
sys.exit(0 if ok_all else 1)
