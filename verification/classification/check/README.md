# Quick checks

All of them at once (about 5 minutes; GAP needed for two of them):

```
bash check/quick.sh      # last line: QUICK STAGE PASSED, or INCOMPLETE if a check could not run, or FAILED
```

What an expert can check in minutes, with their own tools or with these scripts.
These checks do **not** prove extremality (that is the hard part; see [../certificates/](../certificates/)).

## 1. Identity of each lattice (Python 3.11+, standard library only, about 10 seconds)

```
python3 check/check.py                   # all entries
python3 check/check.py lattices/L112.13  # one entry
```

For each `lattices/<id>/entry.toml`: SHA-256 of the files; the Gram matrix is symmetric, integral, even, positive definite (all leading principal minors positive, exact) and of determinant 1;
every generator g satisfies g G gᵀ = G; the stated kissing number and theta coefficients agree with the extremal
theta series of dimension 112. The entry format is documented in [../docs/schema.md](../docs/schema.md).

## 2. Order of the group generated (GAP, about 2 minutes for all entries)

```
python3 check/group_order.py                   # all entries; set GAP=... if gap is not on PATH
python3 check/group_order.py lattices/L112.13  # one entry
```

The generators are reduced modulo 3, which is injective on finite groups of integer matrices (Minkowski); the order
found is compared with `GROUP_ORDER` (or `SUBGROUP_ORDER` for L112.15) in `entry.toml`, and the script exits with
status 1 on a mismatch. Expected: 1 169 280 (L112.01), 292 320 (L112.02), 48 720 (L112.03–L112.12), 24 360 (L112.13,
L112.14, and the subgroup S of L112.15). Equality of orders does not by itself identify the group.

## 2a. The action of SL₂(29) is faithful (GAP, about 2 minutes for all entries)

```
python3 check/faithful.py                      # all entries; set GAP=... if gap is not on PATH
```

The first two matrices of each `generators.txt` (headed "SL_2(29)") generate a group $S$; GAP finds an isomorphism
from its reduction modulo 3 (injective, as above) to SL(2,29), and checks that $-1 \in S$. So SL₂(29) acts
faithfully, not through PSL₂(29). Expected last line: `S = SL_2(29) ACTS FAITHFULLY ON EVERY ENTRY`.

## 3. Construction of L112.03–L112.14 from B0 ⊥ B0 (standard library only, about 15 seconds)

```
python3 check/construction.py
```

Rebuilds each W_b² lattice from the 56-dimensional lattice B0 and checks that it is an even unimodular gluing of B0 ⊥ B0
with index 29⁴⁸, equal to `lattices/<id>/gram.txt` in the given basis, with S acting diagonally. See [../construction/](../construction/).

## 4. Longer exact computations cited in the proof (not part of `quick.sh`)

```
bash check/wb2/run.sh                         # about 6 minutes; compares with the recorded check/wb2/*.out
```

`check/wb2/` holds the exact SageMath computations on the published inputs `construction/W_b2/`:
`inputs.py` (S ≅ SL₂(29) with −1 ∈ S; the commutant is spanned by `base-order.txt`), `forms-chains.py` (the form, the
order O, the 29-adic chain, group-ring images 688/688/784), `hermite.py` (the constants of the Hermite argument),
`lagrangian.py` (25,260 Lagrangian planes, the 288-element group, the twelve lattices in twelve distinct orbits).
`outer_orbits.py` (plain Python with numpy and sympy, about 20 s; run as `python3 check/wb2/outer_orbits.py <repository root>`)
re-derives the outer twist T from L112.07, the 231 orbits and the permutation they undergo under T + T (45 fixed points,
93 transpositions); recorded output `outer_orbits.out`.
`check/gap/` holds the GAP/CTblLib recomputations on the simple groups used for the automorphism groups; see [gap/README.md](gap/README.md).

## 5. Module types and the list of candidates of type U₁₁₂ (SageMath; numpy, gmpy2)

```
python3 check/modules/module_facts.py          # about 2 minutes; recorded output module_facts.out
python3 check/u112/candidates.py               # about 4 minutes; recorded output candidates.out
python3 check/wa2/link_classes.py              # about 1 minute, after two programs of ../L112.01 (see its first lines)
```

These programs were written after the classification, as checks independent of its first (undistributed) programs. They read
only files of this directory. `module_facts.py` checks the computed facts on the types W_a, W_b, R_28, P_56 and P_112:
composition factors modulo 2, 3, 5, 7, 29, the common factors, the dimensions of the group-ring images, the candidates
of the types R_28⁴, P_56² and U_r with their short vectors, and the 29-adic data that exclude P_112. Its input
`modules/data/` (bases of invariant lattices for R_28, P_56, P_112) is written by `modules/components.py` from
permutation modules (about 2 minutes). `candidates.py` puts the 92 Gram matrices of type U₁₁₂ in common coordinates and
shows that their orbits under the unit group fill all 5,400 local choices, so that no lattice is missing.
Expected last lines: `ALL MODULE FACTS CHECKED` and `THE 92 CANDIDATES ARE ALL THE LATTICES L(x)`.

## What these checks cover

`check.py` covers all fifteen entries, including the norm-10 witness for L112.15.
An integer vector of norm 10 gives the upper bound on the minimum. The
lower bound for L112.15 has its own [package](../../L112.15-search/).
The witnesses for the excluded candidates are checked by `classification/check.py`.
The lower bound for L112.03–L112.14 is in [../../wb2-minimum/](../../wb2-minimum/).
