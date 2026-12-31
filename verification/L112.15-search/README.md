# The minimum of L112.15

This package holds the searches that show that L = L112.15 has no non-zero vector of norm 2, 4, 6 or 8. A vector of
norm 10 is given in `lattices/L112.15/norm10.txt`, so the minimum is 10. The paper gives the proof; this file says which
program does each computation, where its log is, and how to repeat it.

| directory | contents |
|---|---|
| `search/` | the search programs and their small inputs |
| `logs/` | the logs of the searches at norms 4 and 6 and of the shells, with `check_logs.py` |
| `replay/` | `run.sh`, which repeats the 407 searches |

The matrices that fix the setting and the logs of the searches at norm 8 are in
[`../classification/certificates/L112.15/`](../classification/certificates/L112.15/).

## The setting

The group S = SL₂(29) acts on L through the two matrices a, b of `lattices/L112.15/generators.txt`. The searches use an
element a of order 28 (the torus), an element C of order 29, an element T of order 3, and an involution J that inverts C.
J is not an automorphism of L but of a 29-neighbour L′; H = L ∩ L′ has index 29 in L, and L is the union of 30 images of
H. The two eigenspaces of J give lattices L₊ and L₋ of rank 56 (sign 0 and 1 in the programs), and N is their norm form.

## The computations

The names in the first column are those of the paper. Programs are in `search/`; logs are in `logs/` unless a directory is
given (`records/` is in the certificate directory).

| name | program | log |
|---|---|---|
| `matrices` | `check_matrices.py` in the certificate directory | `records/MATRICES.txt` |
| `c3-projection` | `check_c3_projection.py` | `c3-projection.log` |
| `norm4`, `norm4-split` | `order3_zero_four.py tetrahedral-split80-rot.sobj` | `zero-four.log` |
| `pure` | `involutive_pure.py 0 4` and `2 4` | `pure-0.log`, `pure-2.log` |
| `signed-min`, `signed-four` | `signed_four_shell.py` (all vectors with N ≤ 4 of L₊ and L₋), then the partner searches below | `search/signed-four-shell/`; `partners-signed-four-*.log` |
| `norm6-zero` | `involutive_order3_fibers.py 0 8 0 --zero-band unbalanced` | `zero-mixed.log` |
| `norm6-five` | the partner searches below | `partners-positive-five-*.log` |
| `norm6-four` | `involutive_order3_fibers.py` and `involutive_six_equal.py`, with the arguments in `norm6-commands.tsv` and `replay/make_jobs.py`; `check_fixed_shell.py` (the representatives and the ranges cover the whole shell) | `norm6-*.log` |
| `refl-0`, `K8-theta` | `verify_order29_parity_inventory.py`; `parity_eight_theta.py` (the norm-8 shells are complete) | `records/REFLECTION-COVERAGE.txt`; `search/parity-eight-theta/` |
| `refl-2` | `order29_reflection_parity.py` | `reflection-0.log`, `reflection-1.log` |
| `triangle-cover` | `order29_parity_triangles.c` | `records/FIXED-Q8-ORDER29-TRIANGLE-COVER-VERIFY.txt` |
| `n8-shells` | `rebuild_seven.py` | `records/FIXED-Q8-SIGNED7-COMPACT-CHECK-*` |
| `n8-short` | `signed_seven_fixed_torus.py` | `fixed-torus.log` |
| `n8-55` | `order29_same_sign_join.py` | `records/FIXED-Q8-ORDER29-SAME-SIGN-5-5-*` |
| `n8-57-77` | `order29_tagged_join.py`, with the arguments in `q8-interval-commands.tsv` | `records/FIXED-Q8-ORDER29-TAGGED-*` |
| `n8-coverage` | `check_records.py` in the certificate directory | `records/TRIANGLE-COVERAGE.txt` |

The norm-7 searches run over all 24,389 residue classes, against shells of about 5 × 10⁸ vectors on each side, in 46 block
pairs and 56 intervals.

All arithmetic that decides a case is exact or uses intervals that contain the exact value. In the norm-8 searches,
floating point chooses pruning functionals and search orders; every bound is recomputed exactly from the functional that
is used, so another choice changes the amount of work but loses no vector. The fiber driver `fiber_iv.c`, used by the
norm-6 searches and `refl-2`, keeps every quantity as an interval of doubles that contains the exact rational value and
tests each leaf in integers. The centres of the affine searches are computed as exact rationals. This matters for
`norm6-four`, where a vector would lie exactly on the bound: `test_fiber_iv.py` has such a vector, which is lost if the
centre is rounded first.

## Checks that take seconds

```sh
cd logs && python3 check_logs.py       # the logs are complete and cover every range; ends with PASS
```

The checks of the matrices and of the norm-8 records are described in the certificate directory.

## Running a program

The programs need Linux on x86-64, a C compiler, numpy, scipy, fpylll and a Python 3 in which `import sage.all` works.
Work on a copy of `verification/`, because the programs write into `search/`.

```sh
cd search
export PYTHONPATH="$PWD:$(cd ../../L112.01/code && pwd)" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
```

`replay/run.sh` regenerates every shell and table from the small inputs (2.1 GB; sizes and SHA-256 values in
`search/shell-data.tsv`) and runs 407 searches in four phases. On 32 cores with 64 GB this took 29 minutes.
`python3 replay/compare.py` compares the new logs and files with those distributed. Two differences are expected and do
not affect the result. The number of pairs tested after pruning can differ in the norm-8 intervals, because the pruning
functionals come from an eigenvalue problem with a four-fold degenerate eigenvalue, whose eigenvectors depend on the
version of LAPACK. One intermediate file of norm-7 data (sign 0, first interval) holds the same vectors with a different
SHA-256; the stage built from it has the listed SHA-256.

The following steps are not among the 407 searches.

```sh
python3 check_fixed_shell.py ../../classification           # FIXED SHELL COVERED, 1 minute
python3 test_fiber_iv.py                                    # TEST PASSED
for s in 0 1; do python3 involutive_shell.py $s 4 8 listed --affine --fast-affine --dual-affine; done
b=involutive-neighbors/signed-coset-affine-basis-1-dual-24.sobj
python3 involutive_shell.py 0 5 6 five-candidates --affine --fast-affine --dual-affine --affine-basis $b
for r in 1 2 3; do
  python3 involutive_shell.py 0 5 6 five-more --candidate-round $r --affine --fast-affine --dual-affine --affine-basis $b
done
```

## The norm-4 shells of L₊ and L₋

The partner searches start from the vectors with N ≤ 4 of L₊ and L₋: 56 and 84 up to sign, all with N = 4. They are
enumerated with the interval enumerator of `../wb2-minimum/enumeration/`.

```sh
python3 signed_four_shell.py prepare signed-four-shell
cc -O2 -std=c11 -fno-fast-math -ffp-contract=off -frounding-math -o enumerate ../../wb2-minimum/enumeration/enumerate.c -lm
for s in 0 1; do ./enumerate N signed-four-shell/L$s-4.in 2 0 1 > signed-four-shell/L$s-4.out; done
python3 signed_four_shell.py check signed-four-shell
```

`search/signed-four-shell/` holds the inputs and outputs; the last command alone checks them in seconds.

## The norm-8 shells of the parity lattices

`refl-0` reads the norm-8 shells of K₊ and K₋ (2,258,256 and 2,252,208 vectors). `parity_eight_theta.py` proves that they
are complete: the theta series of K± lies in the 8-dimensional space M₂₈(Γ₀(2)) and is determined by the vectors of K±
with N ≤ 6 and of its dual with N ≤ 3, which are enumerated with the interval enumerator of `../wb2-minimum/enumeration/`
(the same program `enumerate`, four runs of about 20 minutes each).

```sh
python3 parity_eight_theta.py prepare parity-eight-theta        # fpylll is used for the reduction only
for f in K0 Kd0 K1 Kd1; do ./enumerate N parity-eight-theta/$f-6.in 2 0 1 > parity-eight-theta/$f-6.out; done
python3 parity_eight_theta.py count parity-eight-theta
```

`search/parity-eight-theta/` holds the inputs and outputs; the last command alone checks them in seconds.
