/-
# Error of a sequential sum (ingredient for Lemma A.2, part 3)

The enumerator computes the center `ĉ_k` as `ps[k][j] = fl(ps[k][j+1] − fl(mu[j][k] · y[j]))` (`j` in decreasing
order), and forms the target coordinate `wt[k]` by computing the long double sum `fl_L(c_k + Σ fl_L(c_l · mu[l][k]))`
and rounding it to double. Both have the form "start from an initial value and add the computed terms one by one",
so we prove the bound in that general form.

Model (the standard model including underflow): each computed term `q_j` satisfies `|q_j − p_j| ≤ u|p_j| + η` for the
true term `p_j`, and each addition satisfies `|s_{j+1} − (s_j + q_j)| ≤ u|s_j + q_j| + η`. (A subtraction is an
addition with the sign moved into the term; negation is exact.)

- `sum_err`: `|s_j − σ_j| ≤ (1+u)^{2j} (|s_0 − σ_0| + 3jη) + ((1+u)^{2j} − 1)(|σ_0| + Σ_{i<j} |p_i|)`.
  `σ` is the true partial sum and `s_0 − σ_0` is the error of the initial value. Since `(1+u)^{2j} − 1 ≤ γ_{2j}`,
  this is no weaker than the bound stated with `γ_{2n}`.
-/
import Mathlib

namespace EEUL.SL29

open Finset

/-- Size of the true partial sums. -/
lemma sigma_abs_le (σ p : ℕ → ℝ) (hσ : ∀ j, σ (j + 1) = σ j + p j) :
    ∀ j, |σ j| ≤ |σ 0| + ∑ i ∈ range j, |p i| := by
  intro j
  induction j with
  | zero => simp
  | succ j ih =>
    rw [hσ j, Finset.sum_range_succ]
    have := abs_add_le (σ j) (p j)
    linarith

/-- Error of one addition. -/
lemma one_step (u η A e s q p σ s' : ℝ) (hu : 0 ≤ u) (hu1 : u ≤ 1) (hη : 0 ≤ η) (hA : 0 ≤ A)
    (hσA : |σ| ≤ A) (he : |s - σ| ≤ e)
    (hq : |q - p| ≤ u * |p| + η) (hs : |s' - (s + q)| ≤ u * |s + q| + η) :
    |s' - (σ + p)| ≤ (1 + u) * e + (2 * u + u ^ 2) * (A + |p|) + 3 * η := by
  have hq' : |q| ≤ (1 + u) * |p| + η := by
    have := abs_sub_abs_le_abs_sub q p; linarith
  have hs1 : |s| ≤ A + e := by
    have := abs_sub_abs_le_abs_sub s σ; linarith
  have ht : |s + q| ≤ A + e + (1 + u) * |p| + η := by
    have := abs_add_le s q; linarith
  have hdec : s' - (σ + p) = (s' - (s + q)) + (s - σ) + (q - p) := by ring
  have a1 : |s' - (σ + p)| ≤ |s' - (s + q)| + |s - σ| + |q - p| := by
    rw [hdec]
    exact (abs_add_le _ _).trans (by have := abs_add_le (s' - (s + q)) (s - σ); linarith)
  have hut : u * |s + q| ≤ u * (A + e + (1 + u) * |p| + η) := mul_le_mul_of_nonneg_left ht hu
  have hp : 0 ≤ |p| := abs_nonneg _
  have huA : u * A ≤ (2 * u + u ^ 2) * A := by nlinarith
  have huη : u * η ≤ η := by nlinarith
  have hexp : u * (A + e + (1 + u) * |p| + η) = u * A + u * e + (u + u ^ 2) * |p| + u * η := by ring
  nlinarith

/-- One induction step (bookkeeping of the powers). -/
lemma pow_step (u η P A pa e₀ e e' : ℝ) (j : ℝ) (hu : 0 ≤ u) (hη : 0 ≤ η) (hP : 1 ≤ P) (hA : 0 ≤ A)
    (hpa : 0 ≤ pa) (he₀ : 0 ≤ e₀) (hj : 0 ≤ j)
    (hε : e ≤ P * (e₀ + 3 * j * η) + (P - 1) * A)
    (hε' : e' ≤ (1 + u) * e + (2 * u + u ^ 2) * (A + pa) + 3 * η) :
    e' ≤ P * (1 + u) ^ 2 * (e₀ + 3 * (j + 1) * η) + (P * (1 + u) ^ 2 - 1) * (A + pa) := by
  have h0 : 0 ≤ 1 + u := by linarith
  have hB : 0 ≤ e₀ + 3 * j * η := by positivity
  have s1 : (1 + u) * e ≤ (1 + u) * (P * (e₀ + 3 * j * η)) + (1 + u) * ((P - 1) * A) := by
    have := mul_le_mul_of_nonneg_left hε h0; linarith
  -- (1+u) P B ≤ P (1+u)² B
  have s2 : (1 + u) * (P * (e₀ + 3 * j * η)) ≤ P * (1 + u) ^ 2 * (e₀ + 3 * j * η) := by
    have : (1 + u) * P ≤ P * (1 + u) ^ 2 := by nlinarith
    have := mul_le_mul_of_nonneg_right this hB; nlinarith
  -- (1+u)(P−1) + (2u+u²) ≤ P(1+u)² − 1
  have key : (1 + u) * (P - 1) + (2 * u + u ^ 2) ≤ P * (1 + u) ^ 2 - 1 := by nlinarith
  have s3 : (1 + u) * ((P - 1) * A) + (2 * u + u ^ 2) * A ≤ (P * (1 + u) ^ 2 - 1) * A := by
    have := mul_le_mul_of_nonneg_right key hA; nlinarith
  have s4 : (2 * u + u ^ 2) * pa ≤ (P * (1 + u) ^ 2 - 1) * pa := by
    apply mul_le_mul_of_nonneg_right _ hpa; nlinarith
  have s5 : 3 * η ≤ P * (1 + u) ^ 2 * (3 * η) := by
    have : 1 ≤ P * (1 + u) ^ 2 := by nlinarith
    nlinarith
  have hexp : P * (1 + u) ^ 2 * (e₀ + 3 * (j + 1) * η)
      = P * (1 + u) ^ 2 * (e₀ + 3 * j * η) + P * (1 + u) ^ 2 * (3 * η) := by ring
  nlinarith

theorem sum_err (u η : ℝ) (hu : 0 ≤ u) (hu1 : u ≤ 1) (hη : 0 ≤ η) (m : ℕ) (s σ p q : ℕ → ℝ)
    (hσ : ∀ j, σ (j + 1) = σ j + p j)
    (hq : ∀ j, j < m → |q j - p j| ≤ u * |p j| + η)
    (hs : ∀ j, j < m → |s (j + 1) - (s j + q j)| ≤ u * |s j + q j| + η) :
    ∀ j, j ≤ m → |s j - σ j| ≤ (1 + u) ^ (2 * j) * (|s 0 - σ 0| + 3 * j * η)
      + ((1 + u) ^ (2 * j) - 1) * (|σ 0| + ∑ i ∈ range j, |p i|) := by
  have h1 : 1 ≤ 1 + u := by linarith
  intro j
  induction j with
  | zero => intro _; simp
  | succ j ih =>
    intro hj
    have hjm : j < m := by omega
    have ih' := ih (by omega)
    have hA0 : 0 ≤ |σ 0| + ∑ i ∈ range j, |p i| := by positivity
    have hst := one_step u η (|σ 0| + ∑ i ∈ range j, |p i|) |s j - σ j| (s j) (q j) (p j) (σ j) (s (j + 1))
      hu hu1 hη hA0 (sigma_abs_le σ p hσ j) le_rfl (hq j hjm) (hs j hjm)
    rw [← hσ j] at hst
    have hpw := pow_step u η ((1 + u) ^ (2 * j)) (|σ 0| + ∑ i ∈ range j, |p i|) |p j| |s 0 - σ 0|
      |s j - σ j| |s (j + 1) - σ (j + 1)| (j : ℝ) hu hη (one_le_pow₀ h1) hA0 (abs_nonneg _) (abs_nonneg _)
      (Nat.cast_nonneg j) ih' hst
    have hpow1 : (1 + u) ^ (2 * (j + 1)) = (1 + u) ^ (2 * j) * (1 + u) ^ 2 := by
      rw [← pow_add]; ring_nf
    rw [hpow1, Finset.sum_range_succ]
    push_cast
    have : |σ 0| + (∑ i ∈ range j, |p i| + |p j|) = |σ 0| + ∑ i ∈ range j, |p i| + |p j| := by ring
    rw [this]
    exact hpw

end EEUL.SL29
