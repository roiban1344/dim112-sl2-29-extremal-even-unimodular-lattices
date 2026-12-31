# Extremal even unimodular lattices of dimension 112 with an action of SL₂(29)

This repository holds the lattices, the programs and the records of the computations for the paper *Classification of
the extremal even unimodular lattices of dimension 112 with an action of SL_2(29)*,
[hexagon:2612.13203](https://hexagonmath.org/2612.13203). The same files are archived at
[doi:10.5281/zenodo.25822788](https://doi.org/10.5281/zenodo.25822788). The arguments and the programs were produced
with AI systems (see [AI involvement](#ai-involvement)).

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

Ivan Gauvin has published an
[independent verification](https://github.com/Katabolanga/l112-02-independent-verification/tree/a78893f59d532f9da1b6cb192b8336ceb8acfd45)
that L112.02 has minimum 10.

## Contents

- [`lattices/`](lattices/): the Gram matrix, generators of the group and a vector of norm 10 for each lattice.
  `python3 code/check_lattices.py` checks them exactly (standard library only, about 15 seconds). This shows that each
  matrix is even, unimodular and positive definite, and that the minimum is at most 10. It does not show the minimum.
- [`verification/`](verification/): the programs, inputs and run records behind every computation. See its
  [README](verification/README.md) for the entry point of each step and for the checks to run. The large data
  files are only in the Zenodo record.
- [`code/`](code/): checks of the lattice data, the commutant of type U₁₁₂, the centralizers and outer automorphisms for
  all 15 lattices (`normalizer.py`), and the primes that can divide the order of an automorphism group (`aut-primes/`).
- [`lean-audit/`](lean-audit/): the deductions checked in Lean.
- [`translation/`](translation/): a Japanese translation of version 1 of the paper (PDF). The English paper is the
  authoritative text.

## AI involvement

The mathematics, the programs and the texts of this repository were produced with AI systems (Claude by Anthropic and
Codex by OpenAI) under the direction of roiban1344. The author understands the overall argument but has not finished
checking the proofs and has not read the programs. The computations on which the classification rests have been repeated
from the distributed files, by the same or by a second program. No person other than the author has reviewed them. Reports of errors are welcome.

## Citation and licence

Please cite the paper, [hexagon:2612.13203](https://hexagonmath.org/2612.13203), and, for the lattices, programs and
data, the Zenodo record, [doi:10.5281/zenodo.25822788](https://doi.org/10.5281/zenodo.25822788).

- Programs: MIT licence ([`LICENSE`](LICENSE)).
- Data and text: Creative Commons Attribution 4.0 International ([`LICENSE-CC-BY-4.0`](LICENSE-CC-BY-4.0)).
