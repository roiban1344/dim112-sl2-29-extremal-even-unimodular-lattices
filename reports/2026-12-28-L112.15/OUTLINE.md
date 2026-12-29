# L112.15 is extremal: outline of the proof and how to check it

This is a summary for readers who want to check the claim before the paper appears. It says what each step proves,
which program does the computation, where its record is, and how to repeat it. The paper, which is in preparation,
gives the full arguments. Paths are relative to the root of this repository.

The claim is that L = L112.15 has no non-zero vector of norm 2, 4, 6 or 8. Its minimum is then 10, since a vector of
norm 10 is given in [`norm10.txt`](norm10.txt). The group S = SL₂(29) acts on L through the two matrices of
[`generators.txt`](generators.txt). It acts irreducibly over ℚ (module type U₁₁₂, with commutant a quaternion algebra over
ℚ(√5)).

## The fixed data

All steps start from the Gram matrix and the generators of L. The steps below use the following fixed objects:

- an element a of order 28 of S, whose powers form a torus;
- an element C of order 29;
- an involution J that inverts C. J is not in Aut(L) but in the automorphism group of a 29-neighbour L′ of L;
  H = L ∩ L′ has index 29 in L;
- an element of order 3, given by an explicit word in a and the second generator.

`verification/classification/certificates/L112.15/matrices/fixed-gram-bridge.json` holds these matrices with the bases
and gluing data used by the searches. `check_matrices.py` checks every identity between them exactly. That includes the
index of H, the cover of L by the 30 images of an index-29 sublattice, the eigenspace bases of J, their Gram forms, the
binary and mod-29 gluing, and the masks used in the norm-8 step.

## The steps

| norm | argument | computation (in `verification/L112.15-search/rank112-finish/extremality-audit/` unless stated) | record |
|---|---|---|---|
| 2 | The norm-2 vectors form a root system invariant under S. C has no fixed vector, which leaves only A₂₈. The centre of S would act on A₂₈ by a non-trivial sign. | none (argument) | `verification/classification/certificates/L112.15/norm2.md` |
| 4 | Averaging the scaled projections onto the fixed spaces of the conjugates of the element of order 3 shows that one projection of a norm-4 vector is 0. The kernel splits into parts of rank 32 and 48. The rank-32 part is even unimodular without roots, so it has no vectors of norm 2. The rank-48 part is enumerated up to norm 4, and no vector completes. | `check_c3_projection.py`, `order3_zero_four.py tetrahedral-split80-rot.sobj`, `involutive_pure.py` | `records/` of the L112.15 certificate, `CHECKED.md` |
| 6 | The same averaging is combined with the decomposition into the two eigenspaces of J. A vector of norm 6 splits into signed components whose norms are bounded by the shadow of the odd unimodular lattices of rank 56 involved. This leaves finite shells of signed vectors of norms 5 and 6 and their cosets. All of them are enumerated exactly, and none completes. | `verify_signed_shadow_inventory.py`, `involutive_shell.py`, `involutive_order3_fibers.py`, `involutive_six_equal.py`, `verify_positive_five_matches.py` | `verification/classification/certificates/L112.15/NORM-SIX-RECORDS.md` |
| 8 | Write x in one of the 30 images of the index-29 sublattice. The 29 numbers a_j = (xCʲ, xCʲJ) sum to 0, satisfy \|a_j\| ≤ 3, and have a parity pattern of even weight. Patterns that are symmetric under a reflection are excluded by a complete gluing check of two parity shells (2,258,256 and 2,252,208 vectors). For every other pattern, a covering argument with two tables (660,006 affine classes) finds two positions at distance 1 or 2 whose signed components have norms (5,5), (5,7) or (7,7). These pairs are excluded by exact searches over all 24,389 residue classes, against shells of signed vectors of norm 7 with about 5 × 10⁸ vectors on each side. The work is split into 46 block pairs and 56 intervals. | `order29_reflection_parity.py`, `order29_parity_triangles.c`, `order29_same_sign_join.py`, `signed_seven_fixed_torus.py`, `export_signed_seven.py`, `order29_tagged_join.py` | `verification/classification/certificates/L112.15/recorded-intervals.tsv` and `records/` |

All arithmetic that decides a case is exact, in integers or rationals. Floating point is used only to choose pruning
functionals and search orders. Every bound derived from such a choice is recomputed exactly from the functional that was
actually used, so a different choice changes the amount of work but cannot lose a vector.

## Checks that take seconds

Run from `verification/classification`:

```sh
sage -python certificates/L112.15/verification/check_matrices.py   # the fixed matrices and gluing data
python3 certificates/L112.15/verification/check_records.py         # the records: coverage of all 56 intervals, norm-6 digests
python3 ../../reports/2026-12-28-L112.15/check.py                  # Gram matrix, generators, the norm-10 vector
```

These checks confirm that the records are consistent and cover every case. They do not repeat the searches.

## Repeating the whole computation

`verification/L112.15-search/replay/run.sh` regenerates every shell and table from the small fixed inputs, then runs
all searches: 407 jobs in four phases. Run it on a copy of `verification/`, because it writes the regenerated data
into the tree. The script lists what it needs: Python with Sage (SageMath, or the pip package `passagemath-standard`),
numpy, scipy, fpylll, a C compiler, and about 6 GB of free memory per job. `replay/compare.py` compares the new logs and
hashes with the records.

On 28 December 2026 this was done on one machine with 32 cores (x86-64, 64 GB), in 29 minutes:

- All 407 jobs finished. All 56 norm-8 intervals completed without finding a vector. In each interval, the number of
  compatible pairs examined equals the record.
- Every regenerated shell and table has the recorded SHA-256. This covers the signed norm-5 shells, the norm-6
  inventories, the seven stages of norm-7 data, the two pattern tables and the two norm-8 parity inventories.
- Differences, which do not affect the result:
  - In 36 of the 56 intervals, the number of pairs tested after pruning differs from the record. The pruning
    functionals come from a generalised eigenvalue problem whose largest eigenvalue is four-fold degenerate. A
    different LAPACK chooses a different basis of that eigenspace. The radii are recomputed exactly from the functional
    used, as said above.
  - One intermediate file of norm-7 data (sign 0, the first interval) holds the same vectors as the original but has a
    different SHA-256. The norm-7 stage built from it has the recorded SHA-256. For this reason `run.sh` makes the
    export step warn instead of stop when an input interval file differs, and checks the stage itself.

The generated shells (about 2.1 GB) are not distributed, because `run.sh` rebuilds them. Their SHA-256 values are listed
in `verification/classification/certificates/L112.15/shell-data.tsv` and
`verification/L112.15-search/rank112-finish/extremality-audit/shell-data.tsv`.

## Status

The argument and the programs were produced with AI systems (Claude by Anthropic and Codex by OpenAI) under the
direction of roiban1344. No other person has reviewed them. The repetition described above shows that the distributed
programs reproduce the recorded results. That the searches cover every case rests on the arguments summarised above,
which will appear in the paper.
