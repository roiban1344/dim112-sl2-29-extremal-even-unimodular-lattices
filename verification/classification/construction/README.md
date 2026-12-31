# Constructions

## W_b² (L112.03–L112.14): `W_b2/`

Every lattice of this type is a gluing of two copies of one 56-dimensional lattice B0:

  B0 ⊥ B0 ⊂ L ⊂ (B0 ⊥ B0)^#,  [L : B0 ⊥ B0] = 29⁴⁸,

with S = SL₂(29) acting diagonally. B0 is the W_b-isotypic lattice whose rescaled dual C = (B0^#, 29b) is Nebe's L_{56,6}
(G. Nebe, *Some cyclo-quaternionic lattices*, 1998); minimum 10 by her Corollary 4.6. The even unimodular lattices of this type
fall into 231 classes (orbits of Lagrangian subspaces of the discriminant group); twelve lattices are extremal. The class index of
each lattice is listed in [../lattices/NAMES.md](../lattices/NAMES.md).

| file | content |
|---|---|
| `base-gram.txt` | Gram matrix b of B0 (56 × 56, det 29⁴⁸) |
| `base-S.txt` | two generators of S on B0 |
| `base-order.txt` | a ℤ-basis of the maximal order O of the commutant of S (a quaternion algebra over ℚ ramified at 3 and ∞) |
| `L112.kk-basis.txt` | 29·Bz, where the rows of Bz are a basis of L in the coordinates of B0 ⊥ B0 |
| `L112.kk-lll.txt` | U with gram.txt = Uᵀ (Bz bb Bzᵀ) U |

`python3 check/construction.py` rebuilds all twelve and compares them with `lattices/` (about 15 seconds).

## W_a² (L112.01, L112.02)

Both lattices are {(x, v)/√2 : x ∈ P, v ∈ Q, v ≡ xφ (mod 2Q)} for Nebe's extremal lattices L_{56,2}(𝔐), L_{56,2}(𝔐̃) and an
S-equivariant map φ between the quotients modulo 2. For L112.01, P = Q = L_{56,2}(𝔐̃) and φ is an endomorphism τ with
τ² = −5; for L112.02, P and Q are the two different lattices. The matrices and their checks are in
[../../L112.01/](../../L112.01/) and [../certificates/L112.02/](../certificates/L112.02/).
