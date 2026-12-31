#!/usr/bin/env bash
# All computations of this directory from the start (about 5 hours on 4 cores with 15 GB of memory, see README.md).
# Needs Python 3.11 or later with cypari2, fpylll and numpy, and gcc.
set -eu
cd "$(dirname "$0")"
PY=${PY:-python3}
$PY wb_lattices.py
$PY literature.py
$PY wb_minimum.py -j 4 -J 4
for n in W1_0 W5_1 W0_1 W1_1 M Mt L_56c; do $PY nu.py $n; done
for n in HM_C8 HM_C10 HM_C12 HM_C14 HM_C34 HM_C46 HM_L56 Ozeki dim56min6; do $PY gen.py $n; done
$PY iso.py W1_0 W5_1
$PY iso.py W0_1 W1_1
$PY gen.py BQS --save
$PY iso_bqs.py
$PY compare.py
