# Verification programs and data

This directory holds the programs, inputs and run records behind the computations of the classification. The paper
*Classification of the extremal even unimodular lattices of dimension 112 with an action of SL_2(29)* gives the
arguments. There are four packages:

| directory | contents |
|---|---|
| [`classification/`](classification/) | the 15 lattices with structure data; the classification tables of the candidate lattices of types $W_a^2$, $W_b^2$ and $U_{112}$ with Gram matrices, witnesses of short vectors and isometries; the certificates for L112.02 and L112.15; GAP checks of group facts |
| [`L112.01/`](L112.01/) | the construction, the minimum and the automorphism group of L112.01, and the genus of type $W_a^2$ that contains L112.01 and L112.02 |
| [`wb2-minimum/`](wb2-minimum/) | the minimum of L112.03–L112.14 (type $W_b^2$): the enumerator in interval arithmetic with the logs of its complete run, its inputs, and the check that the reduction applies to the published Gram matrices |
| [`L112.15-search/`](L112.15-search/) | the search programs for the minimum of L112.15, the logs of its jobs, and `replay/` to repeat the whole computation |

The proof that the minimum is 10 is found here:

| lattices | type | programs and data |
|---|---|---|
| L112.01 | $W_a^2$ | [`L112.01/`](L112.01/) |
| L112.02 | $W_a^2$ | [`classification/certificates/L112.02/`](classification/certificates/L112.02/) |
| L112.03–L112.14 | $W_b^2$ | [`wb2-minimum/`](wb2-minimum/) |
| L112.15 | $U_{112}$ | [`L112.15-search/`](L112.15-search/), with the matrices and records in [`classification/certificates/L112.15/`](classification/certificates/L112.15/) |

Each package has its own README.

## Run records and hashes

Some run records quote the SHA-256 of a file that a program read. [`REDACTIONS.tsv`](REDACTIONS.tsv) lists the files whose
comments, paths or names were changed afterwards, with both hashes; no integer was changed.
`python3 check_redactions.py` checks the column for the distributed files.

## Quick checks

The archive `verification.zip` of the Zenodo record contains all data. A git clone lacks the large files (`L112.01/certificates/*.npz`,
`wb2-minimum/data/T116.bin`); copy them from the archive.

Every check ends with a line that says that all of it passed (given in the last column) and exit status 0; any other end
is a failure. "Sage" means a Python 3 in which `import sage.all` works, called `python3` here (`python3 -c 'import
sage.all'` tests this; with some installations it is `sage -python`), with GAP (SmallGrp and CTblLib), numpy, sympy,
gmpy2 and fpylll. The other programs need Python 3.11 or later with numpy. The programs refuse to run under
`python3 -O`, which would remove their assertions. Times are elapsed times on one machine of 2026 with 4 cores.

| command (from this directory) | what it checks | needs | time | last line |
|---|---|---|---|---|
| `python3 ../code/check_lattices.py` | the 15 Gram matrices, generators and vectors of norm 10 | – | 15 s | `ALL PASSED` |
| `cd classification && bash check/quick.sh` | entries (hashes, even, det 1, positive definite, generators), the $W_b^2$ constructions, the duality of type $U_{112}$ on L112.15, every candidate of the classification tables accounted for by a witness or an isometry; with GAP, the group order and faithfulness | – (GAP optional) | 15 min | `QUICK STAGE PASSED` |
| `cd classification && python3 check/modules/module_facts.py` | the computed facts on the module types: composition factors, group-ring images, the excluded types | Sage | 3 min | `ALL MODULE FACTS CHECKED` |
| `cd classification && python3 check/u112/candidates.py` | the 92 candidates of type $U_{112}$ are all the invariant lattices | Sage | 4 min | `THE 92 CANDIDATES ARE ALL THE LATTICES L(x)` |
| `cd classification && bash check/wb2/run.sh` | type $W_b^2$: local images, the form, the 25,260 planes in 231 orbits, the outer action | Sage | 7 min | `ALL PASSED` |
| `cd classification/check/dim56 && python3 compare.py` | dimension 56: the recorded values of the invariant and the three isometries (repeating the computations takes hours, see [its README](classification/check/dim56/README.md)) | cypari2, numpy | 1 s | starts with `PASS compare` |
| `cd wb2-minimum && python3 check_reduction.py` | the frames and gluing of L112.03–L112.14, the table of classes and the targets of the searches | – | 1 min | `ALL CHECKED` |
| `cd wb2-minimum && python3 enumeration/check.py && python3 enumeration/ranges.py` | the logs form a complete run; bounds on every integer of the enumerator | – | 1 min | `PASS` (twice) |
| `cd classification && python3 certificates/L112.15/verification/check_matrices.py` | the fixed matrices of the L112.15 proof: index of $H$, sign bases, gluing, masks, the norm-10 control | Sage | seconds | `All fixed L112.15 matrix identities verified.` |
| `cd classification && python3 certificates/L112.15/verification/check_records.py` | the L112.15 records: reflection and triangle coverage, the 46 block pairs in 56 intervals | – | seconds | see its output |
| `cd L112.15-search/search && python3 parity_eight_theta.py count parity-eight-theta` | the sizes of the norm-8 shells of $K_\pm$, from the recorded enumeration (repeating it takes 80 CPU minutes, see [`L112.15-search/README.md`](L112.15-search/README.md)) | – | seconds | two lines ending in `equal` |
| `cd L112.15-search/search && PYTHONPATH=.:../../L112.01/code python3 signed_four_shell.py check signed-four-shell` | the vectors of norm at most 4 of $L_\pm$, from the recorded enumeration | Sage | seconds | `SIGNED NORM-FOUR SHELLS COMPLETE` |
| `cd L112.15-search/logs && python3 check_logs.py` | the logs of the norm-4 and norm-6 searches of L112.15 are complete and cover every range | – | seconds | `PASS` |
| `cd L112.01 && python3 check_construction.py` | the construction of L112.01 | – | seconds | `L112.01 = L_tau: PASSED` |

The complete computations of the minima:

| command (from this directory) | what it checks | time |
|---|---|---|
| `cd L112.01 && bash code/verify/proof.sh` | the minimum of L112.01: all steps | about 1.2 CPU hours |
| `cd classification/certificates/L112.02 && python3 verification/verify.py` | the minimum of L112.02: all steps; `--sample N` checks only N random certificates in the last step and is not a proof | about 4 hours on 4 cores |
| `wb2-minimum/enumeration/` (see its README) | the minimum of L112.03–L112.14: the 613 jobs of the enumeration | about 85 CPU hours |
| `cd L112.15-search && bash replay/run.sh` (on a copy of `verification/`) | the L112.15 computation: regenerates all shells and tables and runs 407 searches; `replay/compare.py` compares with the distributed logs. [`L112.15-search/README.md`](L112.15-search/README.md) lists the few steps outside `run.sh` | 29 min on 32 cores |

The quick checks do not by themselves establish the minima. The enumerations for L112.03–L112.14 were
run in full with the interval-arithmetic enumerator; [`wb2-minimum/enumeration/README.md`](wb2-minimum/enumeration/README.md)
describes the program, the jobs and how to repeat them.

## Entry points by step of the classification

The rows are those of the table of computations in the appendix of the paper.

| rows | step | entry point |
|---|---|---|
| R01, R03 | rational representations of $S$ of degree 112 and the module types that remain | `classification/check/gap/group-facts.g` (GAP with CTblLib; recorded output `group-facts.out`) |
| O01–O03, O06 | types that split orthogonally or are excluded by local arguments ($W_a+W_b$, $W_b+R_{28}^2$, $P_{112}$ and four others) | `classification/check/modules/module_facts.py` (Sage; output `module_facts.out`), an independent check of the computed facts from the distributed matrices; the dimensions 784 of the images at 2 and 3 used for $W_b$ are in `classification/check/wb2/forms-chains.py` (part d) |
| O04, O05 | types $R_{28}^4$ and $P_{56}^2$: all candidates have short vectors | `classification/classification/check.py`; the candidates are rebuilt by `classification/check/modules/module_facts.py` |
| A01 | type $W_a^2$: the group-ring images at 2, 3, 5, 7, 29 | in `L112.01/`: `python3 code/genus/genus.py local` (after `lattices.py`), on the lattice $L_{56,2}(\mathfrak M)$ of the lemma; `classification/check/modules/module_facts.py` does the same on $L_{56,2}(\widetilde{\mathfrak M})$ |
| A02–A04 | type $W_a^2$: the genus (local data, mass 157/640, the 8 classes and their unitary groups) | in `L112.01/`: `python3 code/genus/lattices.py` (its output is needed first), then `python3 code/genus/genus.py local`, `mass`, `enum` (about 15 minutes in all; SageMath) and `check` (NumPy) |
| A05–A07 | type $W_a^2$: from the 8 classes of the enumeration to the vectors of norm 6 and 8 in six of them and to L112.01 and L112.02 | `classification/check/wa2/link_classes.py` (Sage; output `link_classes.out`), after `lattices.py` and `genus.py enum` of the previous row; the same facts in other bases of the 8 classes: `classification/classification/check.py` |
| A08 | L112.01 has minimum 10 | `L112.01/code/verify/proof.sh` |
| A09 | L112.02 has minimum 10 | `classification/certificates/L112.02/verification/verify.py` |
| B01, B03, B04, B06 | type $W_b^2$: local reduction, the form $B_0$, the 25,260 Lagrangian planes in 231 orbits | `classification/check/wb2/run.sh` (`inputs.py`, `forms-chains.py`, `hermite.py`, `lagrangian.py`, `outer_orbits.py`; recorded outputs `*.out`) |
| B05, B06 | type $W_b^2$: 213 classes with vectors of norm at most 8, the outer action | `classification/classification/check.py` |
| B07 | L112.03–L112.14: construction and action | `classification/check/{construction,check,faithful,group_order}.py` |
| B08–B10 | L112.03–L112.14 have minimum 10: enumerations | `wb2-minimum/enumeration/` (`prepare.py`, `enumerate.c`, `ranges.py`, `check.py`) |
| B11, B15 | L112.03–L112.14: reduction step | `wb2-minimum/check_reduction.py`; the deduction in Lean: `../lean-audit/Audit/Wb2.lean` |
| U01 | type $U_{112}$: the commutant and its local splitting | `../code/check_u112_torus.py` (the argument of the paper), `../code/check_u112_commutant.py` (Sage; a second way, by Hilbert symbols) |
| U02 | type $U_{112}$: the units and the class number of the maximal order | `../code/check_u112_icosian.py` (Sage; output `../code/check_u112_icosian.out`) |
| U03, U04, U07, U08 | type $U_{112}$: local computations; the 92 candidates are complete | `classification/check/u112/candidates.py` (Sage; output `candidates.out`), an independent check from the 92 distributed Gram matrices |
| U06, U09–U13 | type $U_{112}$: duality, Gram matrices, short vectors and isometries of the candidates | `classification/check/dual_form.py`, `classification/classification/check.py` |
| U15 | L112.15 has minimum 10 | `classification/certificates/L112.15/` (matrices, norm-8 logs, checkers) and `L112.15-search/` (search programs, norm-4 and norm-6 logs; its README lists the program and the log of every computation) |
| U16 | L112.15: the norm-8 shells of $K_\pm$ are complete | `L112.15-search/search/parity_eight_theta.py` with `wb2-minimum/enumeration/enumerate.c`; inputs and outputs in `parity-eight-theta/` there |
| D01, D02 | automorphism groups: group facts; centraliser and normaliser of $S$ | `classification/check/gap/`, `classification/check/group_order.py`; `../code/normalizer.py` (Sage; without arguments it treats L112.15 only, otherwise the lattices named) with its output `../code/normalizer.out` for all 15 (52 minutes in all) |
| D03a | pairwise non-isometry within type $W_b^2$ | `classification/check/wb2/outer_orbits.py` (the orbits of the outer action), with the uniqueness of $S$ in the automorphism groups proved in the paper (it uses D01 and the classification of finite simple groups) |
| D04, F01–F03 | the combined statements | no program of their own: they follow from the rows named in the table of the paper. The combination of the stated inputs is checked in Lean in [`../lean-audit/`](../lean-audit/) (its README lists the inputs that are assumed). |
| W56 | the corollary on dimension 56 (not used in the classification) | [`classification/check/dim56/`](classification/check/dim56/) |
| P01 | the remark on the primes dividing the order of an automorphism group (not used in the classification) | [`../code/aut-primes/`](../code/aut-primes/) |

The generated shell arrays of the L112.15 search (about 2.1 GB) are not distributed, since `replay/run.sh` rebuilds them;
their SHA-256 values are in
`L112.15-search/search/shell-data.tsv`.

## Licence

Programs: MIT ([`../LICENSE`](../LICENSE)). Data and text: CC BY 4.0 ([`../LICENSE-CC-BY-4.0`](../LICENSE-CC-BY-4.0)).
