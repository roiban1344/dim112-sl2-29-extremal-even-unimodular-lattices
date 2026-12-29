#!/usr/bin/env bash
# Quick stage: all checks that run in minutes. A check that cannot run (for example, GAP not found) is reported as
# NOT RUN and makes the stage end with "QUICK STAGE INCOMPLETE" and exit status 2; it is never counted as passed.
# What the quick stage does NOT establish: the minimum of any lattice, or the classification (see STATUS.md).
# 数分で終わる検査をすべて走らせる。走らなかった検査（GAP が無いなど）は NOT RUN と表示し、成功とは数えない。
# Usage: bash check/quick.sh            (set GAP=... if gap is not on PATH)
set -u
cd "$(dirname "$0")/.."
PY=${PYTHON:-python3}
GAPCMD=${GAP:-gap}
failed=(); notrun=()

run() {  # name, command...
  local name=$1; shift
  echo "== $name"
  if "$@" > /tmp/quick.$$.out 2>&1; then tail -n 1 /tmp/quick.$$.out; echo "   -> passed"
  else tail -n 5 /tmp/quick.$$.out; echo "   -> FAILED"; failed+=("$name"); fi
}

run "check.py (entries: hashes, symmetric, even, det 1, positive definite, generators, declared theta)" $PY check/check.py
run "construction.py (W_b^2 lattices rebuilt from B0 + B0)" $PY check/construction.py
run "dual_form.py (Prop. 6.4: X# = X s on L112.15)" $PY check/dual_form.py
run "classification/check.py (every candidate accounted for)" $PY classification/check.py
run "claims.py (ledger: no cycle; bounds independent of the minimum of L112.15)" $PY check/claims.py
run "index.py --check (lattices/index.json up to date)" $PY check/index.py --check
run "consistency.py (entries, READMEs, STATUS and ledger agree)" $PY check/consistency.py
if command -v ${GAPCMD%% *} > /dev/null 2>&1; then
  run "group_order.py (GAP)" env GAP="$GAPCMD" $PY check/group_order.py
  run "faithful.py (GAP)" env GAP="$GAPCMD" $PY check/faithful.py
else
  echo "== group_order.py, faithful.py: NOT RUN (GAP not found; set GAP=...)"; notrun+=("group_order.py" "faithful.py")
fi
rm -f /tmp/quick.$$.out

echo
if [ ${#failed[@]} -gt 0 ]; then echo "QUICK STAGE FAILED: ${failed[*]}"; exit 1; fi
if [ ${#notrun[@]} -gt 0 ]; then echo "QUICK STAGE INCOMPLETE (not run: ${notrun[*]})"; exit 2; fi
echo "QUICK STAGE PASSED (this does not establish any minimum or the classification; see STATUS.md)"
