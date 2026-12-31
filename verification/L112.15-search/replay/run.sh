#!/bin/bash
# Replay of all L112.15 computations (generation of the shells and the searches) on one machine.
#
# Work on a copy, since the replay writes the regenerated shells into the tree:
#   cp -r verification /scratch/verification && cd /scratch/verification/L112.15-search && bash replay/run.sh
# Needs: python3 with Sage importable (SageMath, or the pip package passagemath-standard), numpy, scipy, fpylll, a C
# compiler, and about 6 GB of free memory per job. The exit status is 0 only if every job succeeded (at the first or second attempt) and
# all regenerated files match. JOBS (default: all cores) and MEMFREE_GB (default 6) can be set.
# On 32 cores the whole replay took 29 minutes. Output: out/ (driver.log, logs/<job>.log, logs/status.tsv,
# files.sha256 with the SHA-256 of the regenerated files, compare with the records with replay/compare.py).
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$HERE/.." && pwd); OUT=$ROOT/out; mkdir -p "$OUT"
exec > >(tee -a "$OUT/driver.log") 2>&1
echo "start $(date -u +%FT%TZ)"
CLS=$(cd "$ROOT/../classification" && pwd)
echo "38f0848b259e48269347b7e740d5ca735cb4fe72a5b32abcc185e5db752001fe  $CLS/lattices/L112.15/gram.txt" | sha256sum -c || exit 1
A=$ROOT/search; cd "$A"
# export_nohash.py: export_signed_seven.py with the check of the SHA-256 of its input interval files turned into a
# warning. One interval file (sign 0, phase 0, [0,32768)) is regenerated with the same vectors in a different order of
# bytes; the stage built from it, which is what the searches use, is checked against the recorded SHA-256 afterwards.
sed 's/        assert checksum(path) == digest/        (checksum(path) == digest) or print("DIGEST DIFFERS", path, flush=True)/' \
  export_signed_seven.py > export_nohash.py
grep -q 'DIGEST DIFFERS' export_nohash.py || { echo "patch of export_signed_seven.py failed"; exit 1; }
export PYTHONPATH="$A:$(cd ../../L112.01/code && pwd)" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
# The stored shells that the searches read instead of regenerating them must match shell-data.tsv (size, SHA-256,
# row counts); the files that the replay regenerates are checked against the same manifest at the end.
present=$(awk -F'\t' 'NR>1{print $1}' shell-data.tsv | while read -r f; do [ -e "$f" ] && echo "$f"; done)
python3 check_shell_manifest.py $present || { echo "stored shells differ from shell-data.tsv"; exit 1; }
python3 "$HERE/make_jobs.py" && printf 'matrix-and-record-checks\tcd %s && python3 certificates/L112.15/verification/check_matrices.py && python3 certificates/L112.15/verification/check_records.py\n' "$CLS" >> jobs1.tsv
N=${JOBS:-$(nproc)}
for ph in 1 2 3 4; do
  echo "phase $ph $(date -u +%FT%TZ)"; python3 "$HERE/pool.py" jobs$ph.tsv "$N" "${MEMFREE_GB:-6}" "$OUT/logs"
done
awk -F'\t' '$2!=0{print $1}' "$OUT/logs/status.tsv" > "$OUT/failed.txt"
if [ -s "$OUT/failed.txt" ]; then
  echo "retrying $(wc -l < "$OUT/failed.txt") failed jobs"; cat jobs?.tsv | grep -F -f <(sed 's/$/\t/' "$OUT/failed.txt") > retry.tsv
  mkdir -p "$OUT/retry"; python3 "$HERE/pool.py" retry.tsv 8 "${MEMFREE_GB:-6}" "$OUT/retry"
fi
st=0
python3 "$HERE/check_status.py" "$OUT" jobs1.tsv jobs2.tsv jobs3.tsv jobs4.tsv || st=1
sha256sum involutive-neighbors/*.npy involutive-neighbors/*.npz involutive-neighbors/*.sobj involutive-neighbors/*.bin > "$OUT/files.sha256" 2>/dev/null
python3 check_shell_manifest.py > "$OUT/shell-manifest.txt" 2>&1 && echo "shell manifest: all files verified" \
  || { echo "shell manifest: FAILED (see out/shell-manifest.txt)"; st=1; tail -n 3 "$OUT/shell-manifest.txt"; }
cp jobs?.tsv "$OUT/"
echo "end $(date -u +%FT%TZ)"; [ $st = 0 ] && echo "REPLAY COMPLETE" || echo "REPLAY FAILED"
exit $st
