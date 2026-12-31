import Mathlib

/-!
# `thm:layer`, step (c): `S` lies in at most `b ≤ 2` components, and the order count in (e)

The components `Q_i` of `E(A)` act on `V ⊗ ℂ` through tensor products: the constituent on the
isotypic component `V_j` is `⊗_i X_{j,i}`, of degree `∏_i deg X_{j,i} ≤ 112`. For `i ∈ I`
(the components on which `S` projects non-trivially) a non-trivial `X_{j,i}` has degree at
least `14` (G1), and for each `i ∈ I` some `X_{j,i}` is non-trivial. As `14² > 112`, each
`j` has at most one such `i`, so `|I| ≤ b`. The group theory (B1)–(B8), G1 and the tables of
Hiss–Malle are not formalized; they enter as the hypotheses below.
-/

namespace Audit.AutFinal

open Finset

/-- `d i j = deg X_{j,i}`; `nt i j` says `X_{j,i}` is non-trivial. -/
theorem card_I_le {ι κ : Type*} [DecidableEq ι] (I : Finset ι) (J : Finset κ)
    (d : ι → κ → ℕ) (nt : ι → κ → Prop)
    (hpos : ∀ i j, 1 ≤ d i j)
    (hdeg : ∀ i ∈ I, ∀ j ∈ J, nt i j → 14 ≤ d i j)
    (hprod : ∀ j ∈ J, ∏ i ∈ I, d i j ≤ 112)
    (hsome : ∀ i ∈ I, ∃ j ∈ J, nt i j) :
    I.card ≤ J.card := by
  classical
  rcases I.eq_empty_or_nonempty with h | ⟨i0, hi0⟩
  · simp [h]
  obtain ⟨j0, -, -⟩ := hsome i0 hi0
  have : Inhabited κ := ⟨j0⟩
  choose! f hfJ hf using hsome
  apply card_le_card_of_injOn f (fun i hi => hfJ i hi)
  intro i hi i' hi' hii'
  by_contra hne
  have hj := hfJ i hi
  have h1 := hdeg i hi (f i) hj (hf i hi)
  have h2 := hdeg i' hi' (f i) hj (by rw [hii']; exact hf i' hi')
  have hsub : ({i, i'} : Finset ι) ⊆ I := by
    intro x hx; simp at hx; rcases hx with rfl | rfl <;> assumption
  have hle : ∏ x ∈ ({i, i'} : Finset ι), d x (f i) ≤ ∏ x ∈ I, d x (f i) :=
    prod_le_prod_of_subset_of_one_le hsub (fun x _ _ => hpos x (f i))
  rw [prod_pair hne] at hle
  have := hprod (f i) hj
  nlinarith

/-- With `b ≤ 2` isotypic components: `|I| ≤ 2`; for `U₁₁₂`, `b = 1`: `|I| ≤ 1`. -/
theorem card_I_le_two {ι κ : Type*} [DecidableEq ι] (I : Finset ι) (J : Finset κ)
    (hb : J.card ≤ 2) (d : ι → κ → ℕ) (nt : ι → κ → Prop)
    (hpos : ∀ i j, 1 ≤ d i j) (hdeg : ∀ i ∈ I, ∀ j ∈ J, nt i j → 14 ≤ d i j)
    (hprod : ∀ j ∈ J, ∏ i ∈ I, d i j ≤ 112) (hsome : ∀ i ∈ I, ∃ j ∈ J, nt i j) :
    I.card ≤ 2 :=
  (card_I_le I J d nt hpos hdeg hprod hsome).trans hb

/-- Step (e), `T = L₂(q)`: `|2.L₂(q)| = q(q² − 1)` against `|S| = 24360`. -/
theorem e_orders : 29 * (29 ^ 2 - 1) = 24360 ∧ ¬ 24360 ∣ 59 * (59 ^ 2 - 1) ∧
    ¬ 24360 ∣ 173 * (173 ^ 2 - 1) := by decide

end Audit.AutFinal

#print axioms Audit.AutFinal.card_I_le_two
