# Programs for L112.01

In the programs, L is the 56-dimensional lattice L₅₆, L_m its set of vectors of norm m, S = SL₂(29), and L_112 is L112.01.
F0–F5 are the facts of the section of the paper on the minimum of L112.01.

## The minimum: `verify/`

The numbers v0–v7 give the order of the steps. `proof.sh` runs v0–v6.

| step | fact | what is checked | time |
|---|---|---|---|
| `v0_inputs.py` | F0, F4 | L is even unimodular; g₁, g₂ preserve it, generate a group of order 24,360 and commute with τ; τ² = −5, τGτᵀ = 5G; the lattice L_τ is even unimodular and equal to `lattices/L112.01/gram.txt` | 20 s |
| `v1_min_L.py`, `enum_interval.c` | F1 | min L = 6, by an enumeration in interval arithmetic; controls: E₈ (also in skewed bases), the Leech lattice, Leech ⊥ Leech ⊥ E₈, random forms against exhaustive search | 34 min |
| `v2_theta.py` | | the extremal theta series: \|L₆\| = 15,590,400, \|L₈\| = 36,957,286,800 | 1 s |
| `v3_minimal_orbits.py` | F2 | the 656 orbits are all of L₆ | 3 min |
| `v4_norm8_orbits.py` | F3 | the 1,527,984 vectors x_i u_k represent 1,517,130 orbits, which are all of L₈ | 9 min |
| `v5_odd_bounding.py` | F5a | the 656 certificates for the odd cosets | 2 min |
| `v6_canonical_lookup.py` | F5b | no coset of x_i u_k τ contains a vector of norm 8, by canonical forms | 24 min |
| `v7_even_bounding.py` | F5b | the same by the 1,527,984 certificates for the even cosets, a second proof that does not use canonical forms | 24 CPU hours |

[`../even-bounding-fast/`](../even-bounding-fast/) does the check of v7 in about 1.5 CPU hours on a processor with AVX-512 VNNI.

Each step prints `[ok]` or `[FAIL]` for every check, writes `out/<step>.json`, and ends with a nonzero exit code on any
failure. Decisions are made in integer arithmetic; where a matrix product is computed in floating point, the program
first checks that every partial sum is an integer below 2²⁴ (float32) or 2⁵³ (float64), so that the product is exact. The
enumeration of v1 uses outward-rounded intervals.

## The type W_a²: `genus/` (SageMath)

    python3 code/genus/lattices.py                       # Nebe's lattices L_{56,2}(M) from the definition; writes out/nebe/
    python3 code/genus/genus.py local|mass|enum          # the genus, its mass 157/640 and its 8 classes
    python3 code/genus/genus.py check                    # NumPy only: the distributed lattices, witnesses and isometry

`identify_nebe.py` finds the isometry of L₅₆ with L_{56,2}(M̃) (`isometry.py`, `cycloquat.py`).

## The automorphism group of L112.01: `automorphisms/` (SageMath with GAP)

`aut_normalizer.py` computes the centralizer of S and an automorphism that induces the outer automorphism;
`aut_diagonal.py` tests the six involutions of the centralizer; `aut_structure.py` and `endomorphisms.py` give the
structure of the group and its endomorphism ring.

## Shared modules

`lib/` needs only NumPy: reading and hashing of the data, exact arithmetic, the group, canonical forms modulo 2, the
minimal vectors, the enumerator, reports. `sage_tools/` needs SageMath: `centralizer.py` (the ring End_S(L) and the
centralizer), `exact_qfminim.py` (PARI's `qfminim`, checked complete with the enumerator of v1), `equivariant.py`.
