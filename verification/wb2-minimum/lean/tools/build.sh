#!/usr/bin/env bash
# Build lean/ one module at a time (the large data modules need up to about 6.5 GB of memory each; lake would
# otherwise build several at once), then record the theorem types and axioms in axioms.txt.
#   bash tools/build.sh        (from lean/; finished modules are skipped, so the same command resumes)
# Requires the release assets certificates/Wb2/assets/lattices/*.json (see README.md).
set -euo pipefail
cd "$(dirname "$0")/.."
log() { echo "[$(date -Iseconds)] $*"; }
t0=$(date +%s)
python3 tools/gen_data.py
lake exe cache get
mods="EEULFast.SL29Check EEULFast.SL29Num EEULFast EEULFastData.SL29Common EEULFastData.SL29NumData"
for c in C D E F G H I J K L M N; do mods="$mods EEULFastData.SL29Lat$c"; done
for c in C D E F G H I J K L M N; do mods="$mods EEULFastData.SL29Tau$c"; done
mods="$mods EEULFastData EEULFastData.NativeSL29 EEULFastData.NativeSL29Num EEUL.SL29.B0 EEUL.SL29.LatExtremal EEUL.SL29.NumPath EEUL.Native.SL29 EEUL.Native.SL29Num"
for m in $mods; do
  s=$(date +%s); log "build $m"; lake build "$m" 2>&1 | tail -3; log "done $m ($(( $(date +%s) - s )) s)"
done
log "build (default target)"; lake build 2>&1 | tail -3
log "axioms"; lake env lean Axioms.lean > axioms.txt
log "finished in $(( $(date +%s) - t0 )) s"
