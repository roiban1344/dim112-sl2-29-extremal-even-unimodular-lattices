#!/usr/bin/env bash
# Re-run the exact W_b^2 computations of Chapters 3 and 5 and compare with the recorded outputs (about 6 minutes).
# Usage: SAGE="sage -python" bash check/wb2/run.sh
set -u
cd "$(dirname "$0")/../.."
SAGE=${SAGE:-sage -python}
st=0
for f in inputs hermite lagrangian forms-chains; do
  echo "== $f"
  if $SAGE "$PWD/check/wb2/$f.py" > /tmp/wb2.$$.out 2>&1 && diff <(sed 's/ *\[[0-9]* s\]$//' check/wb2/$f.out) <(sed 's/ *\[[0-9]* s\]$//' /tmp/wb2.$$.out) > /dev/null; then
    echo "   -> same output as check/wb2/$f.out"
  else
    tail -n 5 /tmp/wb2.$$.out; echo "   -> FAILED or differs from check/wb2/$f.out"; st=1
  fi
done
rm -f /tmp/wb2.$$.out
exit $st
