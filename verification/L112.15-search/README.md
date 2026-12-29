# Replaying the fixed L112.15 computations

> **Note.** This directory is one of the program packages in `verification/` of this repository, kept as it was used for the
> computations except for the redactions listed in [`../REDACTIONS.tsv`](../REDACTIONS.tsv). Its text predates the paper, which is
> in preparation and will supersede it; links to draft chapters (`proof/`, `paper/`) point to files that are not distributed.
> Status statements below are those of the package at the time of the runs. Where they say that the minimum of L112.15 is
> open, see the later report [`../../reports/2026-12-28-L112.15/`](../../reports/2026-12-28-L112.15/).

To repeat the whole computation in one run, use [`replay/run.sh`](replay/run.sh); see
[`../../reports/2026-12-28-L112.15/OUTLINE.md`](../../reports/2026-12-28-L112.15/OUTLINE.md). The rest of this README
describes the individual steps.

This archive accompanies Theorem 6.7. It contains the original code, small
fixed inputs, shell receipts and the recorded search ranges. It omits the
large archive of generated shell arrays. The source computations apply to
the specific Gram and marked action of L112.15.

1. Check `SHA256SUMS` from the extracted archive root.
2. The fixed lattice data are in `../classification` (the sibling directory
   of this one in `verification/`). Check `../classification/lattices/L112.15/gram.txt`
   against `26711d15aa3a0a96b44555f34fc80b3f4aeb70a84822f48a6cee8e91e37f6568`
   and run `../classification/certificates/L112.15/verification/check_matrices.py`.
   The run records quote the SHA-256 of the file used at run time; see
   `../REDACTIONS.tsv`.
3. Use the toolchain recorded in
   `rank112-finish/extremality-audit/U15-TOOLCHAIN.txt`.
   The runs used SageMath 10.9, Python 3.12.15, GCC 14.2.0,
   NumPy 2.5.4, SciPy 1.18.1 and fpylll 0.6.4 on Linux x86-64.
   Run Python without `-O`. The historic Sage objects are serialized
   inputs. Check their hashes before loading them.

Change into the working directory of the search programs.

```sh
cd rank112-finish/extremality-audit
export PYTHONPATH="$(cd ../wa2-source/code && pwd)"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
fixed=../../../classification
```

## Norm four and the norm-six auxiliary inputs

`check_c3_projection.py` checks the rank-32 projected Gram and its norm-two
shell. `order3_zero_four.py tetrahedral-split80-rot.sobj` repeats the
three complementary residues at norm four. Run both with `sage -python`.
The replay archive includes the fixed rank-32 coordinates, the row basis,
signed gluing, both parity sublattices, the projected forms and the exact
binary orbit table. The first and later versions of the affine driver
are preserved separately. The historical first version and its generated C
source are identified by `../final-audit/U15-Q6-PREWEIGHTED-INPUTS.sha256`.
Its manifest also lists the original fixed input paths.

- `sage -python involutive_pure.py 0 4` and the same command with sign
  `2` check the two pure branches up to lattice norm eight.
- `sage -python involutive_order3_fibers.py 0 8 0 --zero-band unbalanced --fast`
  runs the mixed zero-projection check at the larger bound used for norm six.
- `sage -python verify_positive_five_matches.py` reconciles the positive
  norm-five partitions with their four completion logs.
  `involutive_shell.py` is the affine checker for the listed sources and
  `marked_neighbor_unbalanced_six.py` gives the fixed-(H) check of a
  named source file. Both take a source range and reconstruct a putative
  hit in the public basis. See `--help` for their input conventions.
- The verified entries of `../final-audit/U15-RESUME.tsv` give the
  general-pass ranges for `sage -python involutive_order3_fibers.py 0 6 4
  --side SIDE --start FIRST --stop STOP --fast --package "$fixed"`.
  The signed fixed weights are run with `0 6 4 --fixed-pplus 0 --fast`
  and `0 6 4 --fixed-pplus 8 --fast`.
- `sage -python involutive_six_equal.py 7056 18416 --plan` recomputes
  the four category lengths. For a row of `U15-Q6-EQUAL-RESUME.tsv` pass
  `--category C --start FIRST --stop STOP --proof-confirmed` in place of
  `--plan`. Add `--cyclic-parity` for the logs named
  `INVOLUTIVE-SIX-EQUAL-PARITY-*`. A search may use those exclusions only
  after checking the positive signed norm-five premise. Each interval
  must print its terminal exclusion line.

The scripts compile the interval code with `-O2 -std=c11 -fno-fast-math
-ffp-contract=off`, and the faster fiber driver with `-O3 -fno-fast-math
-ffp-contract=off` and `-lm`. The complete argument lists are in
`involutive_order3_fibers.py`, `involutive_order3_fast.py` and
`involutive_order3_fixed_shell.py`. No prebuilt executable is needed.

## Signed shells and parity data

```sh
for side in 0 1; do
  sage -python verify_signed_shadow_inventory.py "$side"
  sage -python merge_signed_six_supplements.py "$side"
  sage -python verify_signed_six_inventory.py "$side"
done
python3 check_shell_manifest.py involutive-neighbors/shell-0-5.sobj \
  involutive-neighbors/shell-1-5.sobj \
  involutive-neighbors/signed-six-verified-union-0.npz \
  involutive-neighbors/signed-six-verified-union-1.npz
```

The norm-five check recomputes both shadow counts and checks every
candidate by its integral norm and sign representative before saving the
union. The archived candidate partitions and the shadow vectors are
included. The historical producers are `involutive_shadow_three.py`,
`involutive_shadow_three_fixed.py`, `involutive_signed_five.py`,
`signed_five_candidates.py` and `probe_signed_five.py`. For norm six
the supplied closure inventories have already attained the required theta
counts. The producer sources are included for the norm-(5+5) sums,
`signed_six_from_five.py`, their iterative `signed_six_orbit_closure.py`,
and the subsequent searches and merge. The exact shell verifier checks the
norms and distinct full torus-orbit keys of the closure inventories.

`order29_parity_short_sums.py` generates the parity-restricted norm-eight
data by checking the short sums at each relative torus position. Pass the
sign and `--source involutive-neighbors/signed-six-verified-union-SIDE.npz`
to generate a fresh inventory. The two small archived parity inventories
are included for a byte-identical replay of the historical gluing check.

```sh
sage -python verify_order29_parity_inventory.py \
  --side0 involutive-neighbors/order29-parity-eight-sums-0-c63b277a4a70d8d5.npz \
  --side1 involutive-neighbors/order29-parity-eight-side1-fixed-snapshot.npz \
  --six0 involutive-neighbors/signed-six-verified-union-0.npz \
  --six1 involutive-neighbors/signed-six-verified-union-1.npz
sage -python order29_reflection_parity.py "$fixed" 0
sage -python order29_reflection_parity.py "$fixed" 1
```

The parity inventory verifier checks every orbit, compares totals with the
theta coefficient and tests the gluing. A fresh candidate order may
produce different bytes from the historical parity snapshots. The shell
test checks the mathematical count and gluing separately from that
byte identity.

## Norm seven and all nonreflection joins

```sh
cc -O3 -std=c11 order29_parity_triangles.c -o build-orbit/triangle-cover
build-orbit/triangle-cover involutive-neighbors/order29-triangle-edges-1.bin \
  involutive-neighbors/order29-triangle-edges-2.bin
build-orbit/triangle-cover --verify involutive-neighbors/order29-triangle-edges-1.bin \
  involutive-neighbors/order29-triangle-edges-2.bin
sage -python rebuild_seven.py 0
sage -python rebuild_seven.py 1
sage -python check_shell_manifest.py
```

`rebuild_seven.py` uses the ordered receipts for the seven historical
exports. The norm-five and norm-six sums are generated with the archived
relative torus phases, source ranges and skip parameters recorded in
`signed-seven-sources.tsv`. The small supplementary orbit inputs are
shipped with their recorded hashes. Their producers are
`extend_signed_seven.py`, `close_signed_seven_supplement.py` and
`signed_seven_unit_transport.py`. The import checks each candidate's norm
and orbit key and each export must match its archived hash and row count.
The first-stage arrays are large. Keep the same working directory to
reuse finished inputs and stages. `--list` prints the arguments and
`--through-stage` bounds a partial replay.

`q8-interval-commands.tsv` gives the arguments to `sage -python` for all
56 completed intervals, with start and stop obtained from the final
coverage verifier. Indexes are rebuilt as needed. For an interval that
was originally recovered from the finished prefix of a longer run, the
command stops at that prefix. Timings need not match. Check each input
digest and the terminal marker `Exact complete tagged interval FIRST STOP`.
The compiled integer kernels are in `order29_tag_tree.c`; its Python loader
compiles with `-std=c11 -O3 -march=native -Wall -Wextra -Werror -shared -fPIC`.
The C source for orbit keys is `signed_orbit_keys.c`.

For the four direct norm-five pairs, run
`sage -python order29_same_sign_join.py "$fixed" SIDE DIFFERENCE`
for both signs and both differences. `signed_seven_fixed_torus.py`
checks the short-orbit cases excluded from the long-orbit exports.

## Validation scope

The short matrix, shell and congruence checks and the archive manifests
can be repeated separately from the long searches. The generation
commands preserve the original historical inputs where their hashes drive
the recorded interval searches. In particular, some shell constructors
start from supplied small exact orbit witnesses and independently check
that they attain the proven final cardinality. The 1 GB shell archive and
precomputed residue indexes are absent. Replaying the full norm-seven
pipeline will still write multi-gigabyte temporary data on the machine
doing the calculation. This supplement does not report a new end-to-end
run of every generation and search interval.
