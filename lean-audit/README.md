# Lean audit of the delicate deductions

This folder checks, in Lean 4 with Mathlib, the parts of the paper where a short argument combines
several facts and an oversight would be easy to miss. It does not formalize the paper. Computed facts
enter as hypotheses, in the form in which the paper uses them; what is checked is that they imply
the stated conclusion. Labels are those of the LaTeX source of the paper.

| file | what is checked |
|---|---|
| `Audit/Arith.lean` | The arithmetic of Sections `sec:modules` to `sec:u112`: the count of module types in `thm:twelve-types` (50, 20, 12, 8, by `decide`), the three Hermite–Blichfeldt bounds of `lem:order29` (with `π > 3.14`), the Hermite bounds in `lem:lambda1` and `prop:wb2-frame`, `prop:r28-four`, `prop:r28-one` Step 3, `prop:no-unimodular`, the mass `157/640` of `prop:wa2-mass`, the Burnside count 92 of `lem:u112-orbits`, and the prime checks used in `lem:odd-primes`, `lem:prime-two`. |
| `Audit/Glue2.lean` | One deduction for the minima of `L112.01` and `L112.02` (`lem:glue2`): a lattice glued from two lattices of minimum 6 along a map modulo 2 has minimum 10 once conditions (a)–(c) hold (`no_short_classes`, no parity hypothesis; `no_short`, the parity form used for `L112.01`; `c_of_a`, (c) from (a) for `τ² = −5`); the reduction to orbit representatives; the midpoint lemma and the certificates (`lem:midpoint`–`lem:even-coset`); and that for `φ = τ`, `τ² = −5` the condition `(10,6)` follows from `(6,10)` (`ssec:l01-tau`). |
| `Audit/Orbits.lean` | Orbit completeness for `L112.01`, `L112.02`: disjoint orbits whose sizes add up to the number of cosets cover all cosets (`cover_of_card_sum`), and in an even lattice of minimum `≥ 6` two vectors of norm 6 or 8 in one coset of `2L` are equal up to sign (`coset_pair`), so counting cosets is counting pairs `±x`. |
| `Audit/Cases.lean` | The case analysis up to "at most 15": the nine types excluded in `thm:three-types` and the three kept are exactly the twelve types of `thm:twelve-types`, computed from the table of `prop:irreducibles` (`nine_plus_three`); the orbit table of `prop:wb2-orbits`; the 18 surviving classes of `prop:wb2-short` are six pairs and six singles with one representative each (`wb2_disposition`); the dispositions of the 8 classes of `W_a²` and the 92 candidates of `U₁₁₂`; `2 + 12 + 1 = 15`. |
| `Audit/Wb2.lean` | The reduction for `L112.03`–`L112.14` (`lem:wb2-reduction`): the facts (hN), (hT1)–(hT3), (hC) about `B₀` and the assignment of targets exclude vectors of norm `≤ 8` (`no_short`). |
| `Audit/L15.lean` | The norm-8 step for `L112.15` (`prop:n8`): from the identities of `ssec:min15-data` and the outcomes of the searches `pure`, `signed-min`, `signed-four`, `refl-0`, `refl-2`, `triangle-cover`, `n8-55`, `n8-57-77`, the subgroup `H` has no vector of norm 8. `lem:signed`, `lem:parity`, `lem:small`, `prop:refl`, `lem:edge` and the exchange `(7,5) ↦ (5,7)` are proved, not assumed. |
| `Audit/L15Small.lean` | `L112.15`, norms 2, 4, 6: the bound `(174 + √145)/203 < 0.917` and the values of `m_i` it allows (`lem:avg`(3)); both projections of norm 4 in `prop:n4`; in `prop:n6` that the excluded pairs `(4,8)` and `(5,7)` force all signed norms to be 6 (the exclusion of `(8,4)` is not needed there), and that the positive source `p₊ ≤ 14` and negative source `p₋ ≤ 13` cover every fixed weight `f`; in `prop:n2` the finite steps (`S` perfect, `−1 ∉ 𝔖₂₉`, `28 ∣ r`). |
| `Audit/AutFinal.lean` | `thm:layer`, step (c): with degrees `≥ 14` for non-trivial factors and `14² > 112`, `S` projects non-trivially to at most `b ≤ 2` components (`card_I_le_two`); the orders in step (e). |

No file uses `sorry` or adds an axiom; `#print axioms` on the main theorems gives only `propext`,
`Classical.choice` and `Quot.sound`.

Build (about 1 minute after the Mathlib cache is fetched):

```
lake exe cache get
lake build
```

Toolchain: `leanprover/lean4:v4.34.1`, Mathlib `v4.34.1`.

## Where the boundary is

Everything else in the paper is outside Lean: the computations (they enter as hypotheses where a
file uses them), the group theory of Section `sec:aut` (CFSG, Hiss–Malle, (B1)–(B8)), the
module theory (Morita, maximal orders, Nakayama), the mass formula, the root-system argument of
`prop:n2` apart from its finite steps, and the passage from a statement about Gram matrices to
the lattices of Appendix `app:lattices`.
