# The lattices

Names: `L112.01` … `L112.15`, written L₁₁₂^(k) in formulas. The numbering rule is in [NAMES.md](NAMES.md).

One directory per lattice: `gram.txt` (integer Gram matrix), `generators.txt` (row convention x ↦ xg, g G gᵀ = G),
and `entry.toml` in the fields of the Nebe–Sloane Catalogue of Lattices (format: [../docs/schema.md](../docs/schema.md)).
Check them with [../check/](../check/).

| id | module type | family | \|Aut\| | generators given |
|---|---|---|---|---|
| L112.01 | W_a² | I | 1 169 280 | Aut |
| L112.02 | W_a² | I | 292 320 | Aut |
| L112.03, .04, .05, .06 | W_b² | II | 48 720 | Aut (SL₂(29) + a centralizing involution) |
| L112.07, .08, .09, .10, .11, .12 | W_b² | III | 48 720 | Aut (SL₂(29) + an isometry realizing its outer automorphism) |
| L112.13, L112.14 | W_b² | IV | 24 360 | Aut (= SL₂(29)) |
| L112.15 | U₁₁₂ (irreducible) | IV | 24 360 | Aut (= SL₂(29)); `sqrt5.txt` gives the ℤ[(1+√5)/2]-structure |

All fifteen have minimum 10. [../check/](../check/) checks the order of the group that the generators generate; that this
is the whole automorphism group is proved in the paper, with `code/normalizer.py` for the computed part.
