import Mathlib

/-!
# Finite arithmetic used in the classification chapters

Each statement is a check of a number or a finite case analysis that the paper states in words.
Nothing here is a hypothesis.
-/

namespace Audit.Arith

/-! ## `thm:twelve-types` and the remark after it: the module types -/

/-- The fourteen rational irreducible `ℚS`-modules: `(dimension, fixed dimension of an element of
order 29, whether -1 acts as -1)`, in the order of the table of `prop:irreducibles`. -/
def irr : List (ℕ × ℕ × Bool) :=
  [(1,1,false), (28,0,false), (56,0,false), (112,0,false), (29,1,false), (30,2,false),
   (90,6,false), (90,6,false),
   (56,0,true), (56,0,true), (112,0,true), (224,0,true), (60,4,true), (360,24,true)]

/-- All multiplicity vectors with `∑ mᵢ dᵢ = n`. -/
def splits : List (ℕ × ℕ × Bool) → ℕ → List (List ℕ)
  | [], 0 => [[]]
  | [], _ + 1 => []
  | (d, _, _) :: rest, n =>
      (List.range (n / d + 1)).flatMap fun k =>
        (splits rest (n - k * d)).map (k :: ·)

def fixDim (m : List ℕ) : ℕ := (List.zipWith (fun k (x : ℕ × ℕ × Bool) => k * x.2.1) m irr).sum
def faithful (m : List ℕ) : Bool :=
  (List.zipWith (fun k (x : ℕ × ℕ × Bool) => decide (0 < k) && x.2.2) m irr).any id

/-- The remark after `thm:twelve-types`: 50 multisets of total dimension 112, 20 with `-1` acting
non-trivially, 30 with trivial centre; `thm:twelve-types`: exactly 12 have no fixed vector, 8 of them
with `-1` acting non-trivially. -/
theorem module_types :
    (splits irr 112).length = 50 ∧
    ((splits irr 112).filter faithful).length = 20 ∧
    ((splits irr 112).filter (fun m => fixDim m = 0)).length = 12 ∧
    ((splits irr 112).filter (fun m => fixDim m = 0 && faithful m)).length = 8 := by
  decide

/-! ## `lem:order29`: the three Hermite–Blichfeldt estimates

With `γₙⁿ ≤ (2/π)ⁿ Γ(2+n/2)²` (Blichfeldt) the lemma needs `γₙ · 29^{s/n} < 10` for
`(n,s) = (28,3), (56,2), (28,1)`; raised to the `n`-th power these are the statements below,
with `Γ(16) = 15!` and `Γ(30) = 29!`. -/

theorem blichfeldt_28_3 : (2 / Real.pi) ^ 28 * ((Nat.factorial 15 : ℝ)) ^ 2 * 29 ^ 3 < 10 ^ 28 := by
  have hpi : (3.14 : ℝ) < Real.pi := Real.pi_gt_d2
  have h : (2 / Real.pi) < 2 / 3.14 := by
    apply div_lt_div_of_pos_left (by norm_num) (by norm_num) hpi
  have h0 : 0 ≤ 2 / Real.pi := by positivity
  calc (2 / Real.pi) ^ 28 * ((Nat.factorial 15 : ℝ)) ^ 2 * 29 ^ 3
      ≤ (2 / 3.14) ^ 28 * ((Nat.factorial 15 : ℝ)) ^ 2 * 29 ^ 3 := by
        gcongr
    _ < 10 ^ 28 := by simp [Nat.factorial]; norm_num

theorem blichfeldt_56_2 : (2 / Real.pi) ^ 56 * ((Nat.factorial 29 : ℝ)) ^ 2 * 29 ^ 2 < 10 ^ 56 := by
  have hpi : (3.14 : ℝ) < Real.pi := Real.pi_gt_d2
  have h : (2 / Real.pi) < 2 / 3.14 := by
    apply div_lt_div_of_pos_left (by norm_num) (by norm_num) hpi
  calc (2 / Real.pi) ^ 56 * ((Nat.factorial 29 : ℝ)) ^ 2 * 29 ^ 2
      ≤ (2 / 3.14) ^ 56 * ((Nat.factorial 29 : ℝ)) ^ 2 * 29 ^ 2 := by
        gcongr
    _ < 10 ^ 56 := by simp [Nat.factorial]; norm_num

theorem blichfeldt_28_1 : (2 / Real.pi) ^ 28 * ((Nat.factorial 15 : ℝ)) ^ 2 * 29 < 10 ^ 28 := by
  have := blichfeldt_28_3
  have h0 : 0 ≤ (2 / Real.pi) ^ 28 * ((Nat.factorial 15 : ℝ)) ^ 2 := by positivity
  nlinarith

/-! ## `lem:lambda1` and `prop:wb2-frame`: Hermite with `γ₄⁴ = 4`, `γ₈⁸ = 256` -/

/-- `γ₄ · 25^{1/4} < 3.2`, raised to the 4th power. -/
theorem hermite_OK : (4 : ℚ) * 25 < (3.2 : ℚ) ^ 4 := by norm_num
/-- `γ₈ · 81^{1/8} < 4` and `γ₄ · 9^{1/4} < 4`. -/
theorem hermite_Db : (256 : ℕ) * 81 < 4 ^ 8 ∧ (4 : ℕ) * 9 < 4 ^ 4 := by decide

/-- Totally positive elements `(a + c√5)/2` of `O_K` with trace `a ≤ 3`: only `a = 2, c = 0`
(that is `1`) and `a = 3, c = ±1` (that is `φ^{±2}`). Total positivity: `a > 0` and
`a² > 5c²`; integrality: `a ≡ c (mod 2)`. -/
theorem trace_le_three (a c : ℤ) (ha : 0 < a) (ha3 : a ≤ 3) (hpar : (a - c) % 2 = 0)
    (hpos : 5 * c ^ 2 < a ^ 2) : (a = 2 ∧ c = 0) ∨ (a = 3 ∧ (c = 1 ∨ c = -1)) := by
  have hc : c ^ 2 < 2 := by nlinarith
  have hc1 : -1 ≤ c := by nlinarith
  have hc2 : c ≤ 1 := by nlinarith
  interval_cases a <;> interval_cases c <;> simp_all

/-! ## The volume comparison -/

theorem gcd_step (t a b v : ℤ) (ht : t = 19 ∨ t = 23 ∨ t = 11) (h : t * (a - b) = 28 * v)
    (hab : |a - b| ≤ 4) : a = b ∧ v = 0 := by
  rw [abs_le] at hab
  rcases ht with rfl | rfl | rfl <;> omega

theorem seven_step (a b v : ℤ) (h : 4 * (a - b) = 28 * v) (hab : |a - b| ≤ 4) : a = b ∧ v = 0 := by
  rw [abs_le] at hab; omega

/-! ## `prop:r28-one`, Step 3 -/

/-- `|E_a/3^t| = 3^{392 t}` and `|E_b/Π^u| = 3^{392 u}` give `u = t`; the additive exponents
`3^t` and `3^{⌈u/2⌉}` agree, so `t ≤ 1`. -/
theorem goursat_step (t u : ℕ) (h1 : 392 * t = 392 * u) (h2 : t = (u + 1) / 2) : t ≤ 1 := by
  omega

/-! ## `prop:no-unimodular`: no unimodular lattice of type `P₁₁₂` -/

theorem p112_values :
    (([3, 7, 15, 27].sublists).map fun I => (60 + 2 * I.sum) % 28).all (· ≠ 0) = true ∧
    ((([3, 7, 15, 27].sublists).map fun I => (60 + 2 * I.sum) % 28).toFinset =
      ({2, 4, 6, 8, 10, 12, 16, 18, 20, 22, 24, 26} : Finset ℕ)) := by
  decide

/-! ## `prop:r28-four` -/
theorem f29_facts : (12 : ZMod 29) ^ 2 = -1 ∧ (17 : ZMod 29) = -12 ∧ (12 : ZMod 29) * 17 = 1 := by
  decide

/-! ## Counts of Lagrangian planes and orbits (`prop:wb2-orbits`) -/
theorem wb2_counts :
    (29 ^ 2 + 1) * (29 + 1) = 25260 ∧
    2 * 9 + 1 * 12 + 1 * 18 + 2 * 24 + 19 * 36 + 72 * 72 + 134 * 144 = 25260 ∧
    2 + 1 + 1 + 2 + 19 + 72 + 134 = 231 ∧ 213 + 18 = 231 ∧ 2 * 6 + 6 = 18 ∧
    6 + 6 = 12 := by decide

/-! ## `prop:wa2-mass`, `thm:wa2` (type `W_a²`): the mass -/
theorem wa2_mass :
    (1 : ℚ) / 1152 + 1 / 12 + 1 / 288 + 1 / 24 + 1 / 24 + 1 / 20 + 1 / 288 + 1 / 48 = 157 / 640 ∧
    (1 : ℚ) / 16 * (1 / 2) * (157 / 20) = 157 / 640 := by norm_num

/-- Siegel's formula for `ζ_K(-1)` and `ζ_K(-3)`, `K = ℚ(√29)`: the arguments
`(29 - b²)/4` for `b = 1, 3, 5` are `7, 5, 1`. -/
theorem wa2_zeta :
    ((29 - 1) / 4, (29 - 9) / 4, (29 - 25) / 4) = (7, 5, 1) ∧
    (Nat.divisors 7).sum id + (Nat.divisors 5).sum id + (Nat.divisors 1).sum id = 15 ∧
    (Nat.divisors 7).sum (· ^ 3) + (Nat.divisors 5).sum (· ^ 3) + (Nat.divisors 1).sum (· ^ 3)
      = 471 ∧
    (2 * 15 : ℚ) / 60 = 1 / 2 ∧ (2 * 471 : ℚ) / 120 = 157 / 20 := by
  refine ⟨by decide, by decide, by decide, by norm_num, by norm_num⟩

/-! ## `lem:u112-orbits` (type `U₁₁₂`): the orbit count -/

/-- `φ ≡ 6, 24` at the two primes above 29, and `φ ≡ 3` modulo `√5`. -/
theorem phi_mod : ((6 : ZMod 29) ^ 2 = 6 + 1) ∧ ((24 : ZMod 29) ^ 2 = 24 + 1) ∧
    ((3 : ZMod 5) * 2 = 1) := by decide

/-- The reduced traces `±1, ±φ, ±φ⁻¹` of elements of order 3, 5, 6, 10 of `2I` are never
`±2` at the primes above 29 (`φ ↦ 6` or `24`, `φ⁻¹ = φ - 1`). -/
theorem no_fixed_29 : ∀ f : ZMod 29, f ^ 2 = f + 1 →
    ∀ t ∈ ({1, -1, f, -f, f - 1, -(f - 1)} : Finset (ZMod 29)), t ≠ 2 ∧ t ≠ -2 := by
  decide

theorem burnside_92 : (5400 + 15 * 8) / 60 = 92 ∧ (5400 + 15 * 8) % 60 = 0 ∧
    6 * 30 * 30 = 5400 ∧ 15 * 8 / 30 = 4 ∧ 88 * 60 + 4 * 30 = 5400 ∧ 88 + 4 = 92 := by decide

/-! ## Facts F5 and the primes of `lem:odd-primes`, `lem:prime-two` -/

theorem F5 : ¬ (24360 ∣ 59 * (59 ^ 2 - 1)) ∧ ¬ (24360 ∣ 173 * (173 ^ 2 - 1)) ∧
    29 * (29 ^ 2 - 1) = 24360 := by decide

theorem odd_primes_5_11 :
    ((List.range 114).filter fun p => p.Prime ∧ p % 2 = 1 ∧ (p - 1) ∣ 112) = [3, 5, 17, 29, 113] := by
  decide

theorem order_2_mod_29 : orderOf (2 : ZMod 29) = 28 ∧ 112 ^ 2 < 2 ^ 14 := by
  refine ⟨?_, by norm_num⟩
  rw [orderOf_eq_iff (by norm_num)]
  refine ⟨by decide, ?_⟩
  intro m hm hm0
  interval_cases m <;> decide

end Audit.Arith
