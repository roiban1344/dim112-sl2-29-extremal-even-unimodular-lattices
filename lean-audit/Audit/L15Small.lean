import Mathlib

/-!
# `L112.15`, norms 2, 4 and 6: the steps between the searches

`Audit/L15.lean` covers norm 8. Here are the deductions of `prop:n2`, `lem:avg`(3), `prop:n4`
and `prop:n6` that the paper makes in words between two computations. The computations
themselves (the shells, the enumerations, the identities of `\comp{matrices}`) are hypotheses
or are not used. Labels are those of the LaTeX source of the paper.
-/

namespace Audit.L15Small

/-! ## `lem:avg`(3) and the two sentences after it -/

theorem avg_const : (174 + Real.sqrt 145) / 203 < 0.917 := by
  have h : Real.sqrt 145 < 12.1 := by
    rw [Real.sqrt_lt' (by norm_num)]; norm_num
  rw [div_lt_iff₀ (by norm_num)]; linarith

/-- An `m` that is even, nonnegative, not `2`, and at most `0.917 · q`. -/
theorem m_values (m : ℤ) (q : ℕ) (hq : q = 4 ∨ q = 6) (h0 : 0 ≤ m) (he : m % 2 = 0)
    (h2 : m ≠ 2) (hb : (m : ℝ) ≤ (174 + Real.sqrt 145) / 203 * q) :
    (q = 4 → m = 0) ∧ (q = 6 → m = 0 ∨ m = 4) := by
  have hc := avg_const
  have hq0 : (0 : ℝ) ≤ q := by positivity
  have hb' : (m : ℝ) < 0.917 * q := by
    rcases hq with rfl | rfl <;> norm_num at hb ⊢ <;> nlinarith
  refine ⟨fun h => ?_, fun h => ?_⟩
  · subst h
    have : (m : ℝ) < 4 := by norm_num at hb'; linarith
    have : m < 4 := by exact_mod_cast this
    omega
  · subst h
    have : (m : ℝ) < 6 := by norm_num at hb'; linarith
    have : m < 6 := by exact_mod_cast this
    omega

/-! ## `prop:n4`: both projections have norm 4 -/

/-- `a = 2q(e₃₂x)`, `b = 2q(e₄₈x)`: both nonzero (item (2)), even and not 2 (item (1)),
`a + b = 8`. -/
theorem n4_split (a b : ℤ) (ha : 0 < a) (hb : 0 < b) (hae : a % 2 = 0) (hbe : b % 2 = 0)
    (ha2 : a ≠ 2) (hb2 : b ≠ 2) (hs : a + b = 8) : a = 4 ∧ b = 4 := by omega

/-! ## `prop:n6`, case `m = 4`: all signed norms are 6 -/

/-- `N(u⁺ⱼ) = 6 + aⱼ`, `N(u⁻ⱼ) = 6 − aⱼ` with `∑ aⱼ = 0` (`lem:signed`); both at least 4
(`signed-min` and the pure branches); the positive one is not 4 (`signed-four`, the pair
`(4,8)`) and not 5 (`norm6-five`, the pair `(5,7)`). Then every `aⱼ` is 0.
The exclusion of `(8,4)` is not needed for this step. -/
theorem signed_all_six (a : ZMod 29 → ℤ) (hsum : ∑ j, a j = 0)
    (hpos : ∀ j, 4 ≤ 6 + a j) (h4 : ∀ j, 6 + a j ≠ 4) (h5 : ∀ j, 6 + a j ≠ 5) :
    ∀ j, a j = 0 := by
  have hnn : ∀ j, 0 ≤ a j := fun j => by have := hpos j; have := h4 j; have := h5 j; omega
  have := (Finset.sum_eq_zero_iff_of_nonneg (fun j _ => hnn j)).1 hsum
  exact fun j => this j (Finset.mem_univ j)

/-- The fixed weight `f = 3N(u₊P)` and the moving weights: `3N(u_s) = 18` and
`3N(u₊P) + 3N(u₋P) = 8` give `p₊ = 18 − f`, `p₋ = 10 + f`; every `f ∈ [0, 8]` is covered by
the positive source (`p₊ ≤ 14`) or the negative source (`p₋ ≤ 13`), and the split of the
table is by `f ≥ 4` versus `f ≤ 3`. -/
theorem f_cover (f : ℤ) (h0 : 0 ≤ f) (h8 : f ≤ 8) :
    (18 - f ≤ 14 ↔ 4 ≤ f) ∧ (10 + f ≤ 13 ↔ f ≤ 3) ∧ (18 - f ≤ 14 ∨ 10 + f ≤ 13) := by omega

/-- The counts quoted in `prop:n6`. -/
theorem n6_counts :
    112 + 5504 + 4917 + 3440 + 2210 + 2233 = 18416 ∧ 112 = 56 + 56 ∧
    60928 - 16 * 140 = 58688 ∧ 2096 * 28 = 58688 := by decide

/-- The mixed branch of case `m = 0`: `p₊ + p₋ = 36` puts one side at most 18 (≤ 21);
at norm 8 the total is 48. -/
theorem mixed_branch (p q : ℤ) (h : p + q = 36) : p ≤ 18 ∨ q ≤ 18 := by omega

/-! ## `prop:n2`: the steps that are finite checks -/

/-- `S` is perfect: conjugation by `diag(2, 2⁻¹)` multiplies an upper unipotent entry by
`4`, so the commutator is the unipotent element with entry `3t`, and `3` is a unit mod 29. -/
theorem perfect_step : (2 : ZMod 29) * 2 = 4 ∧ ∀ t : ZMod 29, ∃ s, (4 - 1) * s = t := by
  refine ⟨by decide, fun t => ⟨10 * t, ?_⟩⟩
  rw [← mul_assoc]; norm_num; rw [show (30 : ZMod 29) = 1 by decide, one_mul]

/-- `-1 ∉ 𝔖₂₉` on the sum-zero hyperplane: a permutation acting as `-1` would send
`e₁ − e₂` to `e₂ − e₁` and `e₁ − e₃` to `e₃ − e₁`, so it would send `1` both to `2` and to
`3`. Written for the images of the indices. -/
theorem neg_not_perm (σ : Equiv.Perm (Fin 29))
    (h12 : σ 0 = 1 ∧ σ 1 = 0) (h13 : σ 0 = 2 ∧ σ 2 = 0) : False := by
  have := h12.1.symm.trans h13.1; exact absurd this (by decide)

/-- Components of type `A_r` with `28 ∣ r` and one cycle: `r + 1 = 29`. Types `E₆, E₇, E₈`
are excluded by `28 ∣ r`. -/
theorem A28 (r : ℕ) (h : r + 1 = 29) : 28 ∣ r := ⟨1, by omega⟩

theorem not_E : ¬ 28 ∣ 6 ∧ ¬ 28 ∣ 7 ∧ ¬ 28 ∣ 8 := by decide

end Audit.L15Small

#print axioms Audit.L15Small.m_values
#print axioms Audit.L15Small.signed_all_six
#print axioms Audit.L15Small.perfect_step
