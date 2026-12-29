# Preliminary report: the lattice L112.15 is extremal

28 December 2026. Not peer reviewed.

**Claim.** The even unimodular lattice L112.15 of rank 112, on which SL₂(29) acts irreducibly over ℚ, has minimum norm 10. It is therefore extremal.

With the earlier results on the lattices L112.01–L112.14, this would give the following count. Up to isometry, there are exactly **15** positive definite even unimodular lattices of rank 112 with minimum norm 10 whose automorphism group contains a subgroup isomorphic to SL₂(29). Before this result the count was known to be 14 or 15. No such lattice has PSL₂(29) in its automorphism group. The classification assumes this symmetry: it is not a classification of all extremal lattices of rank 112.

## The lattice

| File | Contents | SHA-256 |
|---|---|---|
| [gram.txt](gram.txt) | Gram matrix G, 112 × 112 integers | `bb4c5f6ad4bfa12e651feb6c59bc00a095774f769f6ee26a1d6d13b37368e612` |
| [generators.txt](generators.txt) | Two 112 × 112 integer matrices g with g G gᵀ = G that generate SL₂(29) | `3ff097c2f029e662e707acc85263288fa2f34e4d584b071d4d2520c798f362b6` |
| [norm10.txt](norm10.txt) | A vector v with v G vᵀ = 10 | `5a23142868ebbcc17e89b25772b36a7b49637b2aa706e5bda72a96f78892e4c6` |

Vectors are rows of integer coefficients, and the norm of x is x G xᵀ. `python3 check.py` (standard library only, a few seconds) checks the following: G is symmetric, even, positive definite and of determinant 1; both generators preserve G; and v has norm 10. These checks do not establish the minimum.

## How the minimum was established

[OUTLINE.md](OUTLINE.md) gives, for each step below, the program, its record and how to repeat the whole computation.

An extremal lattice of rank 112 has minimum 10, so the claim is that L112.15 has no non-zero vector of norm 2, 4, 6 or 8. The theta series of an extremal lattice is then determined, and the kissing number of L112.15 is 10,888,335,360.

- **Norm 2.** The norm-2 vectors would form a root system invariant under SL₂(29). An element of order 29 acts without fixed vectors. This leaves only A₂₈, and A₂₈ is excluded because the central element of SL₂(29) would act on it by a non-trivial sign.
- **Norm 4.** An element of order 3 is used. The average of its scaled projections over the conjugates is below the norm, so some projection is 0. The remaining cases are checked by a finite enumeration in rank 48.
- **Norm 6.** The same averaging is used, together with a decomposition into the two eigenspaces of an involution J that inverts an element C of order 29. This reduces the problem to finite shells of signed vectors of norms 5 and 6 and their cosets. All cases were enumerated exactly.
- **Norm 8.** The 30 images of an index-29 sublattice under the group cover the lattice. For a vector x there, the 29 numbers a_j = (xCʲ, xCʲJ) sum to 0 and satisfy |a_j| ≤ 3. Their parity pattern has even weight.
  - Patterns that are symmetric under a reflection are excluded by a complete gluing check of two parity shells. These have 2,258,256 and 2,252,208 vectors.
  - For every other pattern, a covering argument gives two positions with signed norms (5,5), (5,7) or (7,7) at distance 1 or 2. This covers all 660,006 affine classes of such patterns.
  - The pairs are then excluded by exact searches. These run over 24,389 residue classes, against shells of signed vectors of norm 7 with about 5 × 10⁸ vectors on each side.

All arithmetic in the checks is exact, in integers or rationals. Floating point is used only to guide searches whose results are then checked exactly.

## Status

- The argument and the computations were produced with AI systems (Claude by Anthropic and Codex by OpenAI) under the direction of roiban1344. No person other than the author has reviewed them.
- On 28 December 2026 the whole computation was re-run from scratch from the programs and the small fixed inputs, on one 32-core machine in about half an hour. All 407 jobs finished without error:
  - All 56 norm-8 search intervals completed, and none found a vector of norm 8. In every interval, the number of compatible pairs examined equals the original record.
  - Every regenerated shell and table has the same SHA-256 as the original. This covers the signed norm-5 shells, the norm-6 inventories, the seven stages of norm-7 data (about 5 × 10⁸ vectors on each side), the two pattern tables and the two norm-8 parity inventories.
  - The norm-4 check, all norm-6 cases, the reflection-symmetric case, the four (5,5) cases and the short-orbit cases all ended with the recorded exclusion.
- Differences from the original runs, which do not affect the result:
  - In 36 of the 56 intervals, the number of pairs actually tested after pruning differs slightly from the record. The pruning uses integer functionals rounded from eigenvectors of a generalised eigenvalue problem whose largest eigenvalue is four-fold degenerate. A different linear-algebra library picks a different basis of that eigenspace, so the pruning bounds differ.
  - Each bound is computed exactly, by a Cauchy–Schwarz estimate in rational arithmetic, from the functional actually used. Every choice of basis therefore gives a valid bound, and no compatible pair is lost.
  - One intermediate block of norm-7 data has the same number of vectors as the original but a different file hash. The norm-7 stage built from it has the recorded hash.
- A paper with the complete classification, the proofs and all programs is in preparation. This directory may change until then. Cite a specific commit.
