# The lattices

Names: `L112.01` … `L112.15`, written L₁₁₂^(k) in formulas. The order, the provisional letter names used until
October 2026, and the research-side identifiers are in [NAMES.md](NAMES.md).

One directory per lattice: `gram.txt` (integer Gram matrix), `generators.txt` (row convention x ↦ xg, g G gᵀ = G),
and `entry.toml` in the fields of the Nebe–Sloane Catalogue of Lattices (format: [../docs/schema.md](../docs/schema.md)).
Check them with [../check/](../check/).

| id | module type | group | \|Aut\| | generators given | source |
|---|---|---|---|---|---|
| L112.01 | W_a² | I | 1 169 280 | Aut | the L₁₁₂ paper |
| L112.02 | W_a² | I | 292 320 | Aut | the L₁₁₂ paper (genus class 1) |
| L112.03, .04, .05, .06 | W_b² | II | 48 720 | Aut (SL₂(29) + a centralizing involution) | unpublished research files |
| L112.07, .08, .09, .10, .11, .12 | W_b² | III | 48 720 | Aut (SL₂(29) + an isometry realizing its outer automorphism) | unpublished research files |
| L112.13, L112.14 | W_b² | IV | 24 360 | Aut (= SL₂(29)) | unpublished research files |
| L112.15 (candidate 18) | U₁₁₂ (irreducible) | — | ≥ 24 360 (N_Aut(S) = S; Aut not determined) | S = SL₂(29) only; `sqrt5.txt` gives the ℤ[(1+√5)/2]-structure | unpublished research files; **minimum open** |

For L112.03–L112.14, that these generate the *whole* automorphism group rests on a written argument (Aut = normalizer of SL₂(29));
the order of the group they generate is checked by [../check/](../check/). See [../STATUS.md](../STATUS.md) §3.
L112.15 is the candidate whose minimum is open (no vector of norm ≤ 8 found; extremality unproved); see [../STATUS.md](../STATUS.md) §2.
