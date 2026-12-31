#!/usr/bin/env bash
# Re-run the exact W_b^2 computations and compare with the recorded outputs (about 6 minutes); the last line is ALL PASSED.
# Usage: bash check/wb2/run.sh      (SAGE: a Python that can import sage.all and numpy, sympy; default python3 if it can,
#                                    else "sage -python")
set -u
cd "$(dirname "$0")/../.."
if [ -z "${SAGE:-}" ]; then python3 -c "import sage.all" 2>/dev/null && SAGE=python3 || SAGE="sage -python"; fi
st=0
for f in inputs hermite lagrangian forms-chains outer_orbits; do
  echo "== $f"
  if $SAGE "$PWD/check/wb2/$f.py" $([ $f = outer_orbits ] && echo ../..) > /tmp/wb2.$$.out 2>&1 && diff <(sed 's/ *\[[0-9]* s\]$//' check/wb2/$f.out) <(sed 's/ *\[[0-9]* s\]$//' /tmp/wb2.$$.out) > /dev/null; then
    echo "   -> same output as check/wb2/$f.out"
  else
    tail -n 5 /tmp/wb2.$$.out; echo "   -> FAILED or differs from check/wb2/$f.out"; st=1
  fi
done
rm -f /tmp/wb2.$$.out
[ $st = 0 ] && echo 'ALL PASSED' || echo FAILED
exit $st
