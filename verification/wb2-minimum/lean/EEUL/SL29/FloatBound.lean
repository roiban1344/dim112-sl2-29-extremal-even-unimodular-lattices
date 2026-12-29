/-
# Core of the error lemma: upper bound on the partial sums along the path of a genuine point

Part 4 of Lemma A.2 of the appendix (proof/appendix-enumeration.typ).
At level `k` (from `n − 1` down to 0) the enumerator (`run_enum` in
`certificates/Wb2/enum/2026-10-22-sl29-enum.c`) computes
  `d̂ = fl(y_k − ĉ_k)`, `ℓ̂_k = fl(ℓ̂_{k+1} + fl(fl(d̂·d̂)·r_k))` (`ℓ̂_n = 0`).
Floating-point numbers themselves do not appear in Lean: computed values are just real numbers, and the inequalities
coming from the **standard model including underflow** `|fl(x) − x| ≤ u|x| + η` (`u = 2⁻⁵³`, `η = 2⁻¹⁰⁷⁵`) are taken
as hypotheses.
(An earlier version had no `η`. It was added because when d̂ is very small, `d̂·d̂` can underflow and the
relative-error model breaks down.)

- `step_bound`: from one level's computation, `ℓ̂_k ≤ (1+u)³ (ℓ̂_{k+1} + (1+u)² r_k (|d_k| + e_k + η)²) + κ_k`,
  `κ_k = η((1+u)² r_k + (1+u) + 1)`. Here `d_k = y_k − c_k` and `|ĉ_k − c_k| ≤ e_k`.
- `path_bound`: at every level, `ℓ̂_k ≤ (1+u)^{3(n−k)+2} Σ_{i ≥ k} t_i + (1+u)^{3(n−k)} Σ_{i ≥ k} κ_i`.
- `sum_bound`: if `Σ r_i d_i² ≤ R₂`, then `Σ_{i ≥ k} r_i (|d_i| + e_i)² ≤ R₂ + Σ_i r_i (2 √(R₂/r_i) e_i + e_i²)`.
- `genuine_path_bound`: combining these, at every level
  `ℓ̂_k ≤ (1+u)^{3n+2} [R₂ + Σ_i r_i (2 √(R₂/r_i) e_i + e_i²)] + (1+u)^{3n} Σ_i κ_i`
  (here `e_i` is `e_k + η` of `step_bound`).

Parts 1–3 (`R₂`, the coordinate box, the center error) are in `FormBound.lean` and `SumBound.lean`; they are
assembled in `LemmaC.lean`.
-/
import Mathlib

namespace EEUL.SL29

open Finset

/-- One level's computation (standard model including underflow). `a = ℓ̂_{k+1} ≥ 0`, `p₁ = fl(d̂·d̂)`,
`p₂ = fl(p₁·r)`, `ℓ = fl(a + p₂)`. -/
theorem step_bound (u η a r d e dh y c ch p₁ p₂ ℓ : ℝ) (hu : 0 ≤ u) (hη : 0 ≤ η) (ha : 0 ≤ a) (hr : 0 < r)
    (hd : d = y - c) (he : |ch - c| ≤ e)
    (hdh : |dh| ≤ (1 + u) * |y - ch| + η)
    (hp₁ : p₁ ≤ (1 + u) * (dh * dh) + η)
    (hp₂ : p₂ ≤ (1 + u) * (p₁ * r) + η)
    (hℓ : ℓ ≤ (1 + u) * (a + p₂) + η) :
    ℓ ≤ (1 + u) ^ 3 * (a + (1 + u) ^ 2 * (r * (|d| + e + η) ^ 2))
      + η * ((1 + u) ^ 2 * r + (1 + u) + 1) := by
  have h1 : 1 ≤ 1 + u := by linarith
  have h0 : 0 ≤ 1 + u := by linarith
  have hyc : |y - ch| ≤ |d| + e := by
    have : y - ch = (y - c) - (ch - c) := by ring
    rw [this, ← hd]
    exact (abs_sub _ _).trans (by linarith)
  set X := |d| + e + η with hX
  have hX0 : 0 ≤ X := by have := (abs_nonneg _).trans hyc; linarith
  -- |d̂| ≤ (1+u) X
  have hdhX : |dh| ≤ (1 + u) * X := by
    have := mul_le_mul_of_nonneg_left hyc h0
    nlinarith
  have hdh2 : dh * dh ≤ (1 + u) ^ 2 * X ^ 2 := by
    have h2 : dh * dh = |dh| ^ 2 := by rw [sq_abs]; ring
    rw [h2, ← mul_pow]
    exact pow_le_pow_left₀ (abs_nonneg _) hdhX 2
  have hp₁' : p₁ ≤ (1 + u) ^ 3 * X ^ 2 + η := by
    have := mul_le_mul_of_nonneg_left hdh2 h0
    nlinarith
  have hp₂' : p₂ ≤ (1 + u) ^ 4 * (r * X ^ 2) + (1 + u) * r * η + η := by
    have := mul_le_mul_of_nonneg_right hp₁' hr.le
    have := mul_le_mul_of_nonneg_left this h0
    nlinarith
  have hu3 : (1 + u) ≤ (1 + u) ^ 3 := by nlinarith
  have hq : 0 ≤ r * X ^ 2 := by positivity
  have hua : (1 + u) * a ≤ (1 + u) ^ 3 * a := mul_le_mul_of_nonneg_right hu3 ha
  have hcross : (1 + u) * ((1 + u) * r * η) = η * ((1 + u) ^ 2 * r) := by ring
  calc ℓ ≤ (1 + u) * (a + p₂) + η := hℓ
    _ ≤ (1 + u) * (a + ((1 + u) ^ 4 * (r * X ^ 2) + (1 + u) * r * η + η)) + η := by
        have := mul_le_mul_of_nonneg_left hp₂' h0; nlinarith
    _ = (1 + u) * a + (1 + u) ^ 3 * ((1 + u) ^ 2 * (r * X ^ 2))
          + η * ((1 + u) ^ 2 * r + (1 + u) + 1) := by ring
    _ ≤ (1 + u) ^ 3 * a + (1 + u) ^ 3 * ((1 + u) ^ 2 * (r * X ^ 2))
          + η * ((1 + u) ^ 2 * r + (1 + u) + 1) := by linarith
    _ = (1 + u) ^ 3 * (a + (1 + u) ^ 2 * (r * X ^ 2)) + η * ((1 + u) ^ 2 * r + (1 + u) + 1) := by ring

/-- Chain the per-level inequalities. `t i = r_i (|d_i| + e_i)²`; `κ i` is the underflow contribution. -/
theorem path_bound (n : ℕ) (u : ℝ) (hu : 0 ≤ u) (ℓ t κ : ℕ → ℝ) (ht : ∀ i, 0 ≤ t i) (hκ : ∀ i, 0 ≤ κ i)
    (hℓn : ℓ n = 0)
    (hstep : ∀ k, k < n → ℓ k ≤ (1 + u) ^ 3 * (ℓ (k + 1) + (1 + u) ^ 2 * t k) + κ k) :
    ∀ k, k ≤ n → ℓ k ≤ (1 + u) ^ (3 * (n - k) + 2) * ∑ i ∈ Ico k n, t i
      + (1 + u) ^ (3 * (n - k)) * ∑ i ∈ Ico k n, κ i := by
  have h0 : 0 ≤ 1 + u := by linarith
  have h1 : 1 ≤ 1 + u := by linarith
  suffices H : ∀ j, j ≤ n → ℓ (n - j) ≤ (1 + u) ^ (3 * j + 2) * ∑ i ∈ Ico (n - j) n, t i
      + (1 + u) ^ (3 * j) * ∑ i ∈ Ico (n - j) n, κ i by
    intro k hk
    have := H (n - k) (Nat.sub_le _ _)
    rwa [Nat.sub_sub_self hk] at this
  intro j
  induction j with
  | zero => intro _; simp [hℓn]
  | succ j ih =>
    intro hj
    have hk : n - (j + 1) < n := by omega
    have hk1 : n - (j + 1) + 1 = n - j := by omega
    have hS : ∀ f : ℕ → ℝ, ∑ i ∈ Ico (n - (j + 1)) n, f i = f (n - (j + 1)) + ∑ i ∈ Ico (n - j) n, f i := by
      intro f; rw [Finset.sum_eq_sum_Ico_succ_bot hk, hk1]
    have hsumT : 0 ≤ ∑ i ∈ Ico (n - j) n, t i := sum_nonneg fun i _ => ht i
    have hsumK : 0 ≤ ∑ i ∈ Ico (n - j) n, κ i := sum_nonneg fun i _ => hκ i
    have hpow : (1 + u) ^ 2 ≤ (1 + u) ^ (3 * j + 2) := pow_le_pow_right₀ h1 (by omega)
    have hpowκ : 1 ≤ (1 + u) ^ (3 * (j + 1)) := one_le_pow₀ h1
    have ih' := ih (by omega)
    have hA : (1 + u) ^ 2 * t (n - (j + 1)) ≤ (1 + u) ^ (3 * j + 2) * t (n - (j + 1)) :=
      mul_le_mul_of_nonneg_right hpow (ht _)
    have hB : κ (n - (j + 1)) ≤ (1 + u) ^ (3 * (j + 1)) * κ (n - (j + 1)) := by
      have := mul_le_mul_of_nonneg_right hpowκ (hκ (n - (j + 1))); linarith
    have hc3 : 0 ≤ (1 + u) ^ 3 := pow_nonneg h0 3
    calc ℓ (n - (j + 1)) ≤ (1 + u) ^ 3 * (ℓ (n - (j + 1) + 1) + (1 + u) ^ 2 * t (n - (j + 1)))
            + κ (n - (j + 1)) := hstep _ hk
      _ ≤ (1 + u) ^ 3 * ((1 + u) ^ (3 * j + 2) * ∑ i ∈ Ico (n - j) n, t i
            + (1 + u) ^ (3 * j) * ∑ i ∈ Ico (n - j) n, κ i
            + (1 + u) ^ (3 * j + 2) * t (n - (j + 1))) + (1 + u) ^ (3 * (j + 1)) * κ (n - (j + 1)) := by
          rw [hk1]
          have := mul_le_mul_of_nonneg_left (show ℓ (n - j) + (1 + u) ^ 2 * t (n - (j + 1)) ≤
            (1 + u) ^ (3 * j + 2) * ∑ i ∈ Ico (n - j) n, t i + (1 + u) ^ (3 * j) * ∑ i ∈ Ico (n - j) n, κ i
            + (1 + u) ^ (3 * j + 2) * t (n - (j + 1)) by linarith) hc3
          linarith
      _ = (1 + u) ^ (3 * (j + 1) + 2) * ∑ i ∈ Ico (n - (j + 1)) n, t i
            + (1 + u) ^ (3 * (j + 1)) * ∑ i ∈ Ico (n - (j + 1)) n, κ i := by
          rw [hS t, hS κ]; ring

/-- For a genuine point `Σ r_i d_i² ≤ R₂`, so each `|d_i| ≤ √(R₂/r_i)`. -/
theorem sum_bound (n k : ℕ) (R₂ : ℝ) (r d e : ℕ → ℝ) (hr : ∀ i, 0 < r i) (he : ∀ i, 0 ≤ e i)
    (hR : ∑ i ∈ range n, r i * d i ^ 2 ≤ R₂) :
    ∑ i ∈ Ico k n, r i * (|d i| + e i) ^ 2
      ≤ R₂ + ∑ i ∈ range n, r i * (2 * Real.sqrt (R₂ / r i) * e i + e i ^ 2) := by
  have hsub : Ico k n ⊆ range n := fun i hi => by simp [mem_Ico] at hi; simp; omega
  have hdi : ∀ i ∈ range n, |d i| ≤ Real.sqrt (R₂ / r i) := by
    intro i hi
    apply Real.abs_le_sqrt
    rw [le_div_iff₀ (hr i)]
    have : r i * d i ^ 2 ≤ R₂ :=
      (single_le_sum (f := fun i => r i * d i ^ 2) (fun j _ => by have := hr j; positivity) hi).trans hR
    linarith
  have hexp : ∀ i, r i * (|d i| + e i) ^ 2 = r i * d i ^ 2 + r i * (2 * |d i| * e i + e i ^ 2) := by
    intro i; rw [show (|d i| + e i) ^ 2 = d i ^ 2 + (2 * |d i| * e i + e i ^ 2) by rw [add_sq, sq_abs]; ring]; ring
  simp_rw [hexp, sum_add_distrib]
  have hA : ∑ i ∈ Ico k n, r i * d i ^ 2 ≤ R₂ :=
    (sum_le_sum_of_subset_of_nonneg hsub fun i _ _ => by have := hr i; positivity).trans hR
  have hB : ∑ i ∈ Ico k n, r i * (2 * |d i| * e i + e i ^ 2)
      ≤ ∑ i ∈ range n, r i * (2 * Real.sqrt (R₂ / r i) * e i + e i ^ 2) := by
    calc ∑ i ∈ Ico k n, r i * (2 * |d i| * e i + e i ^ 2)
        ≤ ∑ i ∈ Ico k n, r i * (2 * Real.sqrt (R₂ / r i) * e i + e i ^ 2) := by
          apply sum_le_sum; intro i hi
          apply mul_le_mul_of_nonneg_left _ (hr i).le
          have := mul_le_mul_of_nonneg_right (hdi i (hsub hi)) (he i)
          linarith
      _ ≤ ∑ i ∈ range n, r i * (2 * Real.sqrt (R₂ / r i) * e i + e i ^ 2) := by
          apply sum_le_sum_of_subset_of_nonneg hsub
          intro i _ _
          have := hr i; have := he i; positivity
  linarith

/-- **Upper bound on the partial sums along the path of a genuine point** (Lemma A.2, part 4).
`e i` is the bound on the center error plus `η`. -/
theorem genuine_path_bound (n : ℕ) (u R₂ : ℝ) (hu : 0 ≤ u) (ℓ r d e κ : ℕ → ℝ)
    (hr : ∀ i, 0 < r i) (he : ∀ i, 0 ≤ e i) (hκ : ∀ i, 0 ≤ κ i) (hℓn : ℓ n = 0)
    (hR : ∑ i ∈ range n, r i * d i ^ 2 ≤ R₂)
    (hstep : ∀ k, k < n → ℓ k ≤ (1 + u) ^ 3 * (ℓ (k + 1) + (1 + u) ^ 2 * (r k * (|d k| + e k) ^ 2)) + κ k) :
    ∀ k, k ≤ n → ℓ k ≤ (1 + u) ^ (3 * n + 2)
      * (R₂ + ∑ i ∈ range n, r i * (2 * Real.sqrt (R₂ / r i) * e i + e i ^ 2))
      + (1 + u) ^ (3 * n) * ∑ i ∈ range n, κ i := by
  intro k hk
  have h0 : 0 ≤ 1 + u := by linarith
  have h1 : 1 ≤ 1 + u := by linarith
  have ht : ∀ i, 0 ≤ r i * (|d i| + e i) ^ 2 := fun i => by have := hr i; positivity
  have hp := path_bound n u hu ℓ (fun i => r i * (|d i| + e i) ^ 2) κ ht hκ hℓn hstep k hk
  have hs := sum_bound n k R₂ r d e hr he hR
  have hS0 : 0 ≤ ∑ i ∈ Ico k n, r i * (|d i| + e i) ^ 2 := sum_nonneg fun i _ => ht i
  have hK0 : 0 ≤ ∑ i ∈ Ico k n, κ i := sum_nonneg fun i _ => hκ i
  have hsub : Ico k n ⊆ range n := fun i hi => by simp [mem_Ico] at hi; simp; omega
  have hK : ∑ i ∈ Ico k n, κ i ≤ ∑ i ∈ range n, κ i := sum_le_sum_of_subset_of_nonneg hsub fun i _ _ => hκ i
  have hpow : (1 + u) ^ (3 * (n - k) + 2) ≤ (1 + u) ^ (3 * n + 2) := pow_le_pow_right₀ h1 (by omega)
  have hpowκ : (1 + u) ^ (3 * (n - k)) ≤ (1 + u) ^ (3 * n) := pow_le_pow_right₀ h1 (by omega)
  have e1 := mul_le_mul_of_nonneg_right hpow hS0
  have e2 := mul_le_mul_of_nonneg_left hs (pow_nonneg h0 (3 * n + 2))
  have e3 := mul_le_mul_of_nonneg_right hpowκ hK0
  have e4 := mul_le_mul_of_nonneg_left hK (pow_nonneg h0 (3 * n))
  linarith

end EEUL.SL29
