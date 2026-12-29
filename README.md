# Extremal even unimodular lattices of dimension 112 with an action of SL₂(29)

> **Status.** The paper that proves the results below is in preparation. This repository holds the lattices, the
> programs and the records of the computations. Nothing here has been peer reviewed. The arguments and the programs were
> produced with AI systems (see [AI involvement](#ai-involvement)). The author's check of the proofs is not complete.

## The result

An even unimodular lattice of dimension 112 has minimum at most 10. It is called *extremal* if its minimum is 10.

**Claim.** Up to isometry, there are exactly **15** extremal even unimodular lattices of dimension 112 whose
automorphism group contains a subgroup isomorphic to SL₂(29). They are L112.01–L112.15 in [`lattices/`](lattices/). No
extremal lattice of dimension 112 has PSL₂(29) in its automorphism group.

The claim is a classification under this symmetry. It is not a classification of all extremal lattices of
dimension 112.

The proof depends on:

- **Computation.** The minima of all 15 lattices and the exclusion of the other candidate lattices rest on exact
  computer calculations. Some of these are exhaustive searches whose completeness rests on hand arguments.
- **The classification of finite simple groups.** The automorphism groups, and with them the proof that the 15
  lattices are pairwise non-isometric, use it.

| lattices | ℚS-module | automorphism group (order) |
|---|---|---|
| L112.01 | W_a² | 1,169,280 |
| L112.02 | W_a² | 292,320 |
| L112.03–L112.12 | W_b² | 48,720 |
| L112.13, L112.14 | W_b² | 24,360 (= SL₂(29)) |
| L112.15 | U₁₁₂ (irreducible) | 24,360 (= SL₂(29)) |

L112.01 is the lattice of an earlier paper. Its computer-assisted proof is in release
[v2026-10-19.1](https://github.com/roiban1344/112-dimensional-extremal-even-unimodular-lattice/tree/v2026-10-19.1) of
that repository. Ivan Gauvin has published an
[independent verification](https://github.com/Katabolanga/l112-02-independent-verification/tree/a78893f59d532f9da1b6cb192b8336ceb8acfd45)
that L112.02 has minimum 10.

## Contents

- [`lattices/`](lattices/): the Gram matrix, generators of the group and a vector of norm 10 for each lattice.
  `python3 code/check_lattices.py` checks them exactly (standard library only, about 15 seconds). This shows that each
  matrix is even, unimodular and positive definite, and that the minimum is at most 10. It does not show the minimum.
- [`reports/2026-12-28-L112.15/`](reports/2026-12-28-L112.15/): the report that L112.15 is extremal, with an
  [outline of the proof and of the computations](reports/2026-12-28-L112.15/OUTLINE.md).
- [`verification/`](verification/): the programs, inputs and run records behind every computation. See its
  [README](verification/README.md) for the entry point of each step and for the checks to run. A 109 MB data file for
  the lattices L112.03–L112.14 is attached to the release `wb2-assets-v1`.
- [`code/`](code/): checks of the lattice data, the construction of L112.01, the commutant for L112.15, and the
  centraliser of S in Aut(L112.15).

## AI involvement

The mathematics, the programs and the texts of this repository were produced with AI systems (Claude by Anthropic and
Codex by OpenAI) under the direction of roiban1344. The author understands the overall argument but has not finished
checking the proofs and has not read the programs. The computations have been repeated, as described in the READMEs,
but no person other than the author has reviewed them. Reports of errors are welcome.

## Citation and licence

Until the paper appears, cite a specific commit of this repository.

- Programs: MIT licence ([`LICENSE`](LICENSE)).
- Data and text: Creative Commons Attribution 4.0 International ([`LICENSE-CC-BY-4.0`](LICENSE-CC-BY-4.0)).
