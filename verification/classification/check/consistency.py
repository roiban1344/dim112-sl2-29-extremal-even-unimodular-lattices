#!/usr/bin/env python3
"""Check that the entries, README.md, README.ja.md, STATUS.md and docs/claims.tsv state the same status (standard library).
entry.toml・README 両言語・STATUS.md・docs/claims.tsv の状態の記述が一致することを検査する（標準ライブラリのみ）。

Check the catalogue claims, the two README tables and the ledger's
dependencies for the classification. This checks agreement between
the published statements and evidence pointers.
Run / 実行:  python3 check/consistency.py        Exit status 1 on a failed check.
"""
import csv
import re
import subprocess
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FAILED = []


def ok(cond, msg):
    print(("  [ok]   " if cond else "  [FAIL] ") + msg)
    if not cond:
        FAILED.append(msg)


for k in range(1, 16):
    name = f"L112.{k:02d}"
    with (ROOT / f"lattices/{name}/entry.toml").open("rb") as source:
        e = tomllib.load(source)
    c, col = e["catalogue"], e["collection"]
    ok(c.get("PROPERTIES", {}).get("extremal") is True and c["MINIMAL_NORM"] == 10,
       f"{name}: marked extremal, MINIMAL_NORM = 10")
    ok(col["status"]["minimal_norm"].startswith("Label: computer-assisted proof"),
       f"{name}: extremality evidence labelled")

texts = {p: (ROOT / p).read_text(encoding="utf-8") for p in ("README.md", "README.ja.md", "STATUS.md")}
ok("**L112.15: minimum 10.**" in texts["STATUS.md"], "STATUS.md: minimum 10 for L112.15")
for name in ("README.md", "README.ja.md"):
    ok(re.search(r"^\| L112\.15 \|.*(?:Theorem 6\.7|定理6\.7)", texts[name], re.M) is not None,
       f"{name}: L112.15 table refers to Theorem 6.7")

with (ROOT / "docs/claims.tsv").open(newline="") as source:
    claims = {r["id"]: r for r in csv.DictReader(source, delimiter="\t")}
ok(claims["U15"]["label"].startswith("computer-assisted proof")
   and "minimum 10" in claims["U15"]["statement"], "claims.tsv: U15 proves minimum 10")
ok(claims["F02"]["review"].startswith("a"), "claims.tsv: independent checks for F02")
ok(set(claims["F03"]["depends"].split(",")) == {"F01", "F02", "U14", "U15"}
   and claims["F03"]["statement"].startswith("N = 15")
   and claims["F03"]["label"] == "computer-assisted proof", "claims.tsv: exact count and dependencies")

bad = [r"minimum of L112\.15 is (?:open|12)", r"完全に形式化"]
public = [ROOT / p for p in ("README.md", "README.ja.md", "STATUS.md", "DISCLOSURE.md")]
public += sorted((ROOT / "lattices").glob("*/entry.toml")) + sorted((ROOT / "proof").glob("*.typ"))
for p in public:
    t = p.read_text(encoding="utf-8")
    for pat in bad:
        m = re.search(pat, t)
        ok(m is None, f"{p.relative_to(ROOT)}: no '{pat}'" + (f" (found: {m.group(0)!r})" if m else ""))

# published files must not point into the unpublished unpublished material or carry absolute home paths
private = [r"\bplan/", r"PLAN\.md", r"/home/[a-z]", r"/Users/[A-Za-z]",
           r"\bP[0-7][.-][0-9]{2}\b", r"\bnotes P[0-9]"]  # the last two: task IDs of the unpublished tracker
skip = ("plan/", "PLAN.md", "feedback/", "announcement/letter-nebe", ".gitignore", "check/consistency.py")
try:
    files = subprocess.run(["git", "-C", str(ROOT), "ls-files", "-co", "--exclude-standard"],
                           capture_output=True, text=True, check=True).stdout.split("\n")
except (OSError, subprocess.CalledProcessError):
    files = [str(p.relative_to(ROOT)) for p in ROOT.rglob("*") if p.is_file() and ".git" not in p.parts]
hits = []
for f in filter(None, files):
    if f.startswith(skip) or not (ROOT / f).is_file():
        continue
    try:
        t = (ROOT / f).read_text(encoding="utf-8")
    except (UnicodeDecodeError, OSError):
        continue
    hits += [f"{f}: {m.group(0)!r}" for pat in private for m in [re.search(pat, t)] if m]
ok(not hits, "published files: no plan/ or PLAN.md references, no absolute home paths, no tracker task IDs"
   + (" (found: " + "; ".join(hits[:10]) + ")" if hits else ""))

print("CONSISTENT" if not FAILED else f"{len(FAILED)} FAILED")
sys.exit(1 if FAILED else 0)
