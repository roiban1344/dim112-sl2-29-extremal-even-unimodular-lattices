# Verification programs and data

This directory holds the programs, inputs and run records behind the computations of the classification. The paper
that gives the arguments is in preparation. It has three packages:

| directory | contents |
|---|---|
| [`classification/`](classification/) | the 15 lattices with structure data; the classification tables of the candidate lattices of types $W_a^2$, $W_b^2$ and $U_{112}$ with Gram matrices, witnesses of short vectors and isometries; the certificates for L112.02 and L112.15; GAP checks of group facts |
| [`wb2-minimum/`](wb2-minimum/) | the minimum of L112.03–L112.14 (type $W_b^2$): inputs, the enumerator, records of the enumeration runs and of a second run, the Lean formalisation of the reduction step, and checks that connect them |
| [`L112.15-search/`](L112.15-search/) | the search programs for the minimum of L112.15, their receipts, and `replay/` to repeat the whole computation |

The computer-assisted proof for L112.01 is published separately, in release
[v2026-10-19.1](https://github.com/roiban1344/112-dimensional-extremal-even-unimodular-lattice/tree/v2026-10-19.1) of the
repository of the first paper. The construction of L112.01 used in the paper is checked by
[`../code/check_l112_01_construction.py`](../code/check_l112_01_construction.py).

Each package is kept as it was used, with its own README. Text in the packages predates the paper in preparation, which
will supersede it.

## Redactions

Before publication, references to unpublished files (names of private directories and scripts, file paths of the
machines used) were removed from comments, provenance notes and logs. No integer data were changed.
[`REDACTIONS.tsv`](REDACTIONS.tsv) lists every file whose bytes differ from the file used or produced at run time, with
both SHA-256 values. Run records quote the run-time SHA-256, which cannot be recomputed from the distributed file; the
checkers compare against the distributed files. `python3 check_redactions.py` checks the distributed column.

## Quick checks

| command (from this directory) | what it checks | time |
|---|---|---|
| `cd classification && bash check/quick.sh` | entries (hashes, even, det 1, positive definite, generators), the $W_b^2$ constructions, the duality of Prop. 6.4 on L112.15, every candidate of the classification tables accounted for by a witness or an isometry, the claims ledger; with GAP, the group order and faithfulness | about 15 min |
| `cd wb2-minimum && bash code/verify/quick.sh` | inputs, the action of $S$, the $W_b^2$ constructions (needs GAP with SmallGrp) | about 10 min |
| `cd wb2-minimum && bash code/verify/fetch.sh && python3 -I code/verify/v5_wb2_links.py` | the records of the $W_b^2$ enumeration runs against their inputs, targets and the Gram matrices (fetches the 109 MB release asset `wb2-assets.tar`) | about 2 min |
| `cd classification && sage -python certificates/L112.15/verification/check_matrices.py` | the fixed matrices of the L112.15 proof: index of $H$, sign bases, gluing, masks, the norm-10 control | seconds |
| `cd classification && python3 certificates/L112.15/verification/check_records.py` | the L112.15 records: reflection and triangle coverage, the 46 block pairs in 56 intervals, norm-six digests | seconds |
| `cd classification/certificates/L112.02 && python3 verification/verify.py` | the minimum of L112.02: all steps; `--sample N` checks only N random certificates in the last step and is not a proof | about 9 CPU-hours |
| `cd L112.15-search && bash replay/run.sh` (on a copy of `verification/`) | the whole L112.15 computation: regenerates all shells and tables and runs all 407 searches; `replay/compare.py` compares with the records (see [`../reports/2026-12-28-L112.15/OUTLINE.md`](../reports/2026-12-28-L112.15/OUTLINE.md)) | 29 min on 32 cores |

The quick checks do not by themselves establish the minima. The searches for L112.02 and L112.15 are repeated in full by
the last two commands; the enumerations for L112.03–L112.14 are recorded runs, linked to their inputs by `v5_wb2_links.py`.

## Entry points by step of the classification

"Not distributed" means that the program that produced the recorded result is not part of this release; the step rests
on a recorded run.

| step | entry point |
|---|---|
| rational representations of $S$ of degree 112 and the module types that remain | not distributed (recorded runs) |
| types that split orthogonally or are excluded by local arguments ($W_a+W_b$, $W_b+R_{28}^2$, $P_{112}$ and four others) | not distributed (recorded runs) |
| types $R_{28}^4$ and $P_{56}^2$: all candidates have short vectors | `classification/classification/check.py` |
| type $W_a^2$: the genus (local data, mass 157/640, the 8 classes and their unitary groups) | the L112.01 package cited above (`code/supplementary/genus/`) |
| type $W_a^2$: Gram matrices of the 8 classes, short vectors of 6 of them | `classification/classification/check.py` |
| L112.01 has minimum 10 | the L112.01 package cited above (`code/verify/`) |
| L112.02 has minimum 10 | `classification/certificates/L112.02/verification/verify.py` |
| type $W_b^2$: local reduction, the form $B_0$, the 25,260 Lagrangian planes in 231 orbits | `classification/check/wb2/run.sh` (`inputs.py`, `forms-chains.py`, `hermite.py`, `lagrangian.py`; recorded outputs `*.out`) |
| type $W_b^2$: 213 classes with vectors of norm at most 8, the outer action | `classification/classification/check.py` |
| L112.03–L112.14: construction and action | `classification/check/{construction,check,faithful,group_order}.py`, `wb2-minimum/code/verify/v0_inputs.py`, `v1_action.py`, `v2_construction.py` |
| L112.03–L112.14 have minimum 10: enumeration runs | `wb2-minimum/certificates/Wb2/enum-v2/enum.c`, `wb2-minimum/code/verify/v5_wb2_links.py`; see `wb2-minimum/certificates/Wb2/theorem_code_map.md` |
| L112.03–L112.14: reduction step and numerical bounds | `wb2-minimum/lean/` (Lean 4) |
| type $U_{112}$: commutant and its local splitting | `../code/check_u112_commutant.py` (Sage) |
| type $U_{112}$: local computations and the 92 candidates | not distributed (recorded runs) |
| type $U_{112}$: duality, Gram matrices, short vectors and isometries of the candidates | `classification/check/dual_form.py`, `classification/classification/check.py` |
| L112.15 has minimum 10 | `classification/certificates/L112.15/` (matrices, records, checkers) and `L112.15-search/` (search programs; see its README); summary in [`../reports/2026-12-28-L112.15/`](../reports/2026-12-28-L112.15/) |
| automorphism groups: group facts | `classification/check/gap/`, `classification/check/group_order.py`; for L112.15, `../code/normalizer.py` (Sage) |
| automorphism groups and non-isometry: centraliser searches and Hom enumerations | not distributed (recorded runs) |

The generated shell arrays of the L112.15 search (about 2.1 GB) are not distributed, since `replay/run.sh` rebuilds them;
their SHA-256 values are in
`classification/certificates/L112.15/shell-archive.sha256` and `shell-data.tsv`.

## Licence

Programs: MIT ([`../LICENSE`](../LICENSE)). Data and text: CC BY 4.0 ([`../LICENSE-CC-BY-4.0`](../LICENSE-CC-BY-4.0)).
