#!/usr/bin/env bash
# The computational facts F0-F5 for the minimum of L112.01: steps v0-v6, about 1.2 CPU hours, under 4 GB of memory.
# Step v7 (certificates for the even cosets) is a second proof of F5b and is run separately; see README.md.
# Each step writes out/<step>.json. Python is run with -I, so PYTHON* environment variables are ignored.
set -euo pipefail
PY=${PYTHON:-python3}
D="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# Stop at once if numpy or a certificate file is missing (see preflight.sh).
. "$D/preflight.sh"
preflight "$PY" reduction_L.txt min_reps.npz norm8_reps.npz centralizer.npz odd_bounding.npz
for s in v0_inputs v1_min_L v2_theta v3_minimal_orbits v4_norm8_orbits v5_odd_bounding v6_canonical_lookup; do
  $PY -I "$D/$s.py"
done
echo "proof verification (v0-v6) passed"
