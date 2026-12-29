/-
# Assembling Lemma A.2: floating-point enumeration does not cut the path of a genuine point

Combines `FormBound` (parts 1, 2), `SumBound` (the sequential sums of part 3) and `FloatBound` (part 4).

**Floating-point numbers do not appear in Lean.** The enumerator's computed values (`ŵ_k`, the intermediate center
values `S k i`, `d̂_k`, `ℓ̂_k`, etc.) are real variables, and every hypothesis is an inequality of the form of the
standard model including underflow, `|fl(x) − x| ≤ u|x| + η`. The GSO values `r`, `μ` are exactly the double values
(dyadic rationals) that the enumerator reads from its file.

The bounding quantities (`F`, `t`, `Λ`, `R₁`, `s₁`, `s₂`, `R₂`, `D_j`, `Y_j`, `e_k`, `ρ_i`, …) are taken as hypotheses
without square roots, so they can be checked inside Lean by rational arithmetic (`EEULFast.SL29Num`, `NumSound`).

- `reindex`: reindexing the center sum.
- `center_err`: the center error (Lemma A.2, part 3).
- `lemmaC`: the whole lemma. The conclusion is `ℓ̂_k ≤ H` at every level, where
  `H = (1+u)^{3n+2} (R₂ + Σ r_i (2ρ_i(e_i + η) + (e_i + η)²)) + (1+u)^{3n} Σ η((1+u)² r_i + (1+u) + 1)`.
  The enumerator descends when `ℓ̂_k ≤ R + 1/2`, so if `H < R + 1/2`, no level of the path of a genuine point is cut.
-/
import EEUL.SL29.FormBound
import EEUL.SL29.SumBound
import EEUL.SL29.FloatBound

namespace EEUL.SL29

open Finset

/-- Indices of the sum taken from the top down (`j = n − 1, …, k + 1`). -/
lemma reindex (n k : ℕ) (hk : k < n) (f : ℕ → ℝ) :
    ∑ i ∈ range (n - 1 - k), f (n - 1 - i) = ∑ j ∈ Ico (k + 1) n, f j := by
  rw [sum_Ico_eq_sum_range, show n - (k + 1) = n - 1 - k by omega]
  rw [← sum_range_reflect]
  apply sum_congr rfl; intro i hi; simp only [mem_range] at hi
  congr 1; omega

/-- Lemma A.2, part 3: the difference between the computed center `S (n−1−k)` at level `k` and the true center
`w − Σ_{j>k} μ_{jk} y_j`. `S 0 = ŵ`, `S (i+1) = fl(S i + Q i)`, `Q i = −fl(μ_{j k} y_j)` (`j = n − 1 − i`). -/
theorem center_err (n k : ℕ) (hk : k < n) (u η : ℝ) (hu : 0 ≤ u) (hu1 : u ≤ 1) (hη : 0 ≤ η)
    (μ : ℕ → ℕ → ℝ) (y Y : ℕ → ℝ) (what w ew W : ℝ) (S Q : ℕ → ℝ)
    (hS0 : S 0 = what) (hw : |what - w| ≤ ew) (hW : |w| ≤ W)
    (hY : ∀ j ∈ Ico (k + 1) n, |y j| ≤ Y j)
    (hQ : ∀ i, i < n - 1 - k →
      |Q i - (-(μ (n - 1 - i) k * y (n - 1 - i)))| ≤ u * |μ (n - 1 - i) k * y (n - 1 - i)| + η)
    (hS : ∀ i, i < n - 1 - k → |S (i + 1) - (S i + Q i)| ≤ u * |S i + Q i| + η) :
    |S (n - 1 - k) - (w - ∑ j ∈ Ico (k + 1) n, μ j k * y j)|
      ≤ (1 + u) ^ (2 * (n - 1 - k)) * (ew + 3 * (n - 1 - k : ℕ) * η)
        + ((1 + u) ^ (2 * (n - 1 - k)) - 1) * (W + ∑ j ∈ Ico (k + 1) n, |μ j k| * Y j) := by
  set m := n - 1 - k with hm
  set p : ℕ → ℝ := fun i => -(μ (n - 1 - i) k * y (n - 1 - i)) with hp
  set σ : ℕ → ℝ := fun i => w + ∑ i' ∈ range i, p i' with hσdef
  have hσ : ∀ j, σ (j + 1) = σ j + p j := fun j => by simp only [σ, sum_range_succ]; ring
  have hq : ∀ i, i < m → |Q i - p i| ≤ u * |p i| + η := by
    intro i hi; have := hQ i hi; simp only [p, abs_neg]; exact this
  have h := sum_err u η hu hu1 hη m S σ p Q hσ hq hS m le_rfl
  have hσm : σ m = w - ∑ j ∈ Ico (k + 1) n, μ j k * y j := by
    simp only [σ, p, sum_neg_distrib]
    rw [reindex n k hk (fun j => μ j k * y j)]; ring
  have hσ0 : σ 0 = w := by simp [σ]
  have hpabs : ∑ i ∈ range m, |p i| ≤ ∑ j ∈ Ico (k + 1) n, |μ j k| * Y j := by
    have : ∑ i ∈ range m, |p i| = ∑ j ∈ Ico (k + 1) n, |μ j k * y j| := by
      simp only [p, abs_neg]; exact reindex n k hk (fun j => |μ j k * y j|)
    rw [this]; apply sum_le_sum; intro j hj; rw [abs_mul]
    exact mul_le_mul_of_nonneg_left (hY j hj) (abs_nonneg _)
  rw [hσm, hσ0, hS0] at h
  have h1 : 1 ≤ 1 + u := by linarith
  have hP : 0 ≤ (1 + u) ^ (2 * m) := pow_nonneg (by linarith) _
  have hP1 : 0 ≤ (1 + u) ^ (2 * m) - 1 := by have := one_le_pow₀ (n := 2 * m) h1; linarith
  have a1 : (1 + u) ^ (2 * m) * (|what - w| + 3 * m * η) ≤ (1 + u) ^ (2 * m) * (ew + 3 * m * η) :=
    mul_le_mul_of_nonneg_left (by linarith) hP
  have a2 : ((1 + u) ^ (2 * m) - 1) * (|w| + ∑ i ∈ range m, |p i|)
      ≤ ((1 + u) ^ (2 * m) - 1) * (W + ∑ j ∈ Ico (k + 1) n, |μ j k| * Y j) :=
    mul_le_mul_of_nonneg_left (by linarith) hP1
  linarith

/-- Lemma A.2, part 3, first half: the target coordinate `ŵ_k = −(double) fl_L(τ̃_k + Σ_{l>k} τ̃_l μ_{lk})`
(mode C only; in modes T and N, `ŵ = 0` with no error). The long double sum runs in increasing `l`
(`l = k + 1 + i`). `u_L, η_L` are the model for long double, and `u, η` the model for rounding to double. -/
theorem wt_err (n k : ℕ) (hk : k < n) (uL ηL u η : ℝ) (huL : 0 ≤ uL) (huL1 : uL ≤ 1) (hηL : 0 ≤ ηL)
    (hu : 0 ≤ u) (hη : 0 ≤ η) (μ : ℕ → ℕ → ℝ) (τt : ℕ → ℝ) (S Q : ℕ → ℝ) (x what A : ℝ)
    (hS0 : S 0 = τt k)
    (hQ : ∀ i, i < n - 1 - k → |Q i - τt (k + 1 + i) * μ (k + 1 + i) k| ≤ uL * |τt (k + 1 + i) * μ (k + 1 + i) k| + ηL)
    (hS : ∀ i, i < n - 1 - k → |S (i + 1) - (S i + Q i)| ≤ uL * |S i + Q i| + ηL)
    (hx : |x - S (n - 1 - k)| ≤ u * |S (n - 1 - k)| + η) (hwhat : what = -x)
    (hA : |τt k| + ∑ l ∈ Ico (k + 1) n, |τt l * μ l k| ≤ A) :
    |what - (-(τt k + ∑ l ∈ Ico (k + 1) n, τt l * μ l k))|
      ≤ (1 + u) * ((1 + uL) ^ (2 * (n - 1 - k)) * (3 * (n - 1 - k : ℕ) * ηL)
          + ((1 + uL) ^ (2 * (n - 1 - k)) - 1) * A) + u * A + η := by
  set m := n - 1 - k with hm
  set p : ℕ → ℝ := fun i => τt (k + 1 + i) * μ (k + 1 + i) k with hp
  set σ : ℕ → ℝ := fun i => τt k + ∑ i' ∈ range i, p i' with hσdef
  have hσ : ∀ j, σ (j + 1) = σ j + p j := fun j => by simp only [σ, sum_range_succ]; ring
  have h := sum_err uL ηL huL huL1 hηL m S σ p Q hσ hQ hS m le_rfl
  have hre : ∀ f : ℕ → ℝ, ∑ i ∈ range m, f (k + 1 + i) = ∑ l ∈ Ico (k + 1) n, f l := by
    intro f; rw [sum_Ico_eq_sum_range, show n - (k + 1) = m by omega]
  have hσm : σ m = τt k + ∑ l ∈ Ico (k + 1) n, τt l * μ l k := by
    simp only [σ, p]; rw [hre (fun l => τt l * μ l k)]
  have hσ0 : σ 0 = τt k := by simp [σ]
  have hpA : |σ 0| + ∑ i ∈ range m, |p i| ≤ A := by
    rw [hσ0]; simp only [p]; rw [hre (fun l => |τt l * μ l k|)]; exact hA
  have hs0 : |S 0 - σ 0| = 0 := by rw [hS0, hσ0]; simp
  rw [hs0, zero_add] at h
  set EL := (1 + uL) ^ (2 * m) * (3 * (m : ℕ) * ηL) + ((1 + uL) ^ (2 * m) - 1) * A with hEL
  have hP1 : 0 ≤ (1 + uL) ^ (2 * m) - 1 := by
    have := one_le_pow₀ (n := 2 * m) (show 1 ≤ 1 + uL by linarith); linarith
  have hEL' : |S m - σ m| ≤ EL := by
    refine h.trans ?_
    have := mul_le_mul_of_nonneg_left hpA hP1
    simp only [hEL]; linarith
  have hσA : |σ m| ≤ A := (sigma_abs_le σ p hσ m).trans hpA
  have hSm : |S m| ≤ A + EL := by have := abs_sub_abs_le_abs_sub (S m) (σ m); linarith
  have hEL0 : 0 ≤ EL := (abs_nonneg _).trans hEL'
  rw [hwhat, ← hσm]
  have : -x - -σ m = -(x - σ m) := by ring
  rw [this, abs_neg]
  have h1 : |x - σ m| ≤ |x - S m| + |S m - σ m| := by
    have : x - σ m = (x - S m) + (S m - σ m) := by ring
    rw [this]; exact abs_add_le _ _
  have h2 := mul_le_mul_of_nonneg_left hSm hu
  nlinarith

/-- **Lemma A.2** (the whole lemma). -/
theorem lemmaC (n : ℕ) (G : ℕ → ℕ → ℝ) (r : ℕ → ℝ) (μ : ℕ → ℕ → ℝ) (hr : ∀ i, 0 < r i)
    (hsym : ∀ i j, G i j = G j i)
    (u η : ℝ) (hu : 0 ≤ u) (hu1 : u ≤ 1) (hη : 0 ≤ η)
    -- 1: form error
    (F t Λ R δ R₁ s₁ s₂ R₂ : ℝ) (hF : 0 ≤ F) (ht : 0 < t)
    (hE : ∑ i ∈ range n, ∑ j ∈ range n, (G i j - Gt n r μ i j) ^ 2 ≤ F ^ 2)
    (hpos : ∀ z, t * nsq n z ≤ qf n G z)
    (hrow : ∀ i ∈ range n, ∑ j ∈ range n, |G i j| ≤ Λ)
    (hR₁ : R * (1 + F / t) ≤ R₁) (hs₁ : 0 ≤ s₁) (hs₁' : R₁ ≤ s₁ ^ 2) (hs₂ : 0 ≤ s₂) (hs₂' : Λ + F ≤ s₂ ^ 2)
    (hδ : 0 ≤ δ) (hR₂ : (s₁ + s₂ * δ) ^ 2 ≤ R₂)
    -- 2: coordinate box
    (V : ℕ → ℕ → ℝ) (D T Y : ℕ → ℝ)
    (hV : ∀ i ∈ range n, ∀ j ∈ range n, ∑ k ∈ range n, V j k * Mt μ i k = if i = j then 1 else 0)
    (hD : ∀ j ∈ range n, ∑ k ∈ range n, V j k ^ 2 / r k ≤ D j)
    (hY : ∀ j ∈ range n, 0 ≤ Y j - T j ∧ R₂ * D j ≤ (Y j - T j) ^ 2)
    -- target (true τ and double τ̃)
    (τ τt : ℕ → ℝ) (hT : ∀ j ∈ range n, |τt j| ≤ T j) (hδτ : nsq n (fun i => τt i - τ i) ≤ δ ^ 2)
    -- the genuine point
    (y : ℕ → ℝ) (hy : qf n G (fun i => y i + τ i) ≤ R)
    -- 3: center computation
    (what ew W e : ℕ → ℝ) (S Q : ℕ → ℕ → ℝ)
    (hS0 : ∀ k, S k 0 = what k)
    (hw : ∀ k, k < n → |what k - (-(τt k + ∑ l ∈ Ico (k + 1) n, τt l * μ l k))| ≤ ew k)
    (hW : ∀ k, k < n → |(-(τt k + ∑ l ∈ Ico (k + 1) n, τt l * μ l k))| ≤ W k)
    (hQ : ∀ k, k < n → ∀ i, i < n - 1 - k →
      |Q k i - (-(μ (n - 1 - i) k * y (n - 1 - i)))| ≤ u * |μ (n - 1 - i) k * y (n - 1 - i)| + η)
    (hSS : ∀ k, k < n → ∀ i, i < n - 1 - k → |S k (i + 1) - (S k i + Q k i)| ≤ u * |S k i + Q k i| + η)
    (he : ∀ k, k < n → (1 + u) ^ (2 * (n - 1 - k)) * (ew k + 3 * (n - 1 - k : ℕ) * η)
        + ((1 + u) ^ (2 * (n - 1 - k)) - 1) * (W k + ∑ j ∈ Ico (k + 1) n, |μ j k| * Y j) ≤ e k)
    (he0 : ∀ k, 0 ≤ e k)
    -- 4: partial-sum computation
    (ℓ dh p₁ p₂ : ℕ → ℝ) (hℓn : ℓ n = 0) (hℓ0 : ∀ k, 0 ≤ ℓ k)
    (hdh : ∀ k, k < n → |dh k| ≤ (1 + u) * |y k - S k (n - 1 - k)| + η)
    (hp₁ : ∀ k, k < n → p₁ k ≤ (1 + u) * (dh k * dh k) + η)
    (hp₂ : ∀ k, k < n → p₂ k ≤ (1 + u) * (p₁ k * r k) + η)
    (hℓ : ∀ k, k < n → ℓ k ≤ (1 + u) * (ℓ (k + 1) + p₂ k) + η)
    -- rational upper bounds on √(R₂/r_i)
    (ρ : ℕ → ℝ) (hρ : ∀ i ∈ range n, 0 ≤ ρ i ∧ R₂ / r i ≤ ρ i ^ 2) :
    ∀ k, k ≤ n → ℓ k ≤ (1 + u) ^ (3 * n + 2)
        * (R₂ + ∑ i ∈ range n, r i * (2 * ρ i * (e i + η) + (e i + η) ^ 2))
      + (1 + u) ^ (3 * n) * ∑ i ∈ range n, η * ((1 + u) ^ 2 * r i + (1 + u) + 1) := by
  have h0 : 0 ≤ 1 + u := by linarith
  set z : ℕ → ℝ := fun i => y i + τt i with hz
  -- 1: q̃(y + τ̃) ≤ R₂
  have hq1 : qt n r μ (fun i => y i + τ i) ≤ R₁ := (qt_le_R1 n G r μ F t R hF ht hE hpos _ hy).trans hR₁
  have hq2 : qt n r μ (fun i => τt i - τ i) ≤ (s₂ * δ) ^ 2 := by
    have := qt_le_lam n G r μ F Λ hF hE hsym hrow (fun i => τt i - τ i)
    have hn := nsq_nonneg n (fun i => τt i - τ i)
    calc qt n r μ (fun i => τt i - τ i) ≤ (Λ + F) * nsq n (fun i => τt i - τ i) := this
      _ ≤ s₂ ^ 2 * δ ^ 2 := mul_le_mul hs₂' hδτ hn (sq_nonneg _)
      _ = (s₂ * δ) ^ 2 := by ring
  have hqz : qt n r μ z ≤ R₂ := by
    have hadd := qt_add_le n r μ hr (fun i => y i + τ i) (fun i => τt i - τ i)
    have hzeq : (fun i => (y i + τ i) + (τt i - τ i)) = z := by funext i; simp only [z]; ring
    rw [hzeq] at hadd
    have r1 : Real.sqrt (qt n r μ (fun i => y i + τ i)) ≤ s₁ := by
      rw [show s₁ = Real.sqrt (s₁ ^ 2) from (Real.sqrt_sq hs₁).symm]; exact Real.sqrt_le_sqrt (hq1.trans hs₁')
    have r2 : Real.sqrt (qt n r μ (fun i => τt i - τ i)) ≤ s₂ * δ := by
      rw [show s₂ * δ = Real.sqrt ((s₂ * δ) ^ 2) from (Real.sqrt_sq (by positivity)).symm]
      exact Real.sqrt_le_sqrt hq2
    have r3 : Real.sqrt (qt n r μ (fun i => y i + τ i)) + Real.sqrt (qt n r μ (fun i => τt i - τ i))
        ≤ s₁ + s₂ * δ := by linarith
    have r4 := pow_le_pow_left₀ (by positivity) r3 2
    linarith
  -- 2: |y_j| ≤ Y_j
  have hyY : ∀ j ∈ range n, |y j| ≤ Y j := by
    intro j hj
    have hc := coord_bound n r μ hr V (D j) hV j hj (hD j hj) z
    have hD0 : 0 ≤ D j := (sum_nonneg fun k _ => by have := hr k; positivity).trans (hD j hj)
    have h1 : z j ^ 2 ≤ (Y j - T j) ^ 2 := by
      have := mul_le_mul_of_nonneg_left hqz hD0; nlinarith [(hY j hj).2]
    have h2 : |z j| ≤ Y j - T j := by
      have := (pow_le_pow_iff_left₀ (abs_nonneg (z j)) (hY j hj).1 (by norm_num : (2 : ℕ) ≠ 0)).1
        (by rw [sq_abs]; exact h1)
      exact this
    have h3 : |y j| ≤ |z j| + |τt j| := by
      have : y j = z j - τt j := by simp [z]
      rw [this]; exact abs_sub _ _
    have := hT j hj; linarith
  -- 3: center error
  set c : ℕ → ℝ := fun k => (-(τt k + ∑ l ∈ Ico (k + 1) n, τt l * μ l k)) - ∑ j ∈ Ico (k + 1) n, μ j k * y j
    with hc
  have hce : ∀ k, k < n → |S k (n - 1 - k) - c k| ≤ e k := by
    intro k hk
    have hYk : ∀ j ∈ Ico (k + 1) n, |y j| ≤ Y j := fun j hj => hyY j (by simp [mem_Ico] at hj; simp; omega)
    have := center_err n k hk u η hu hu1 hη μ y Y (what k) _ (ew k) (W k) (S k) (Q k) (hS0 k) (hw k hk) (hW k hk)
      hYk (hQ k hk) (hSS k hk)
    exact this.trans (he k hk)
  -- d_k = y_k − c_k = L_k(z), Σ r d² = q̃(z)
  set d : ℕ → ℝ := fun k => y k - c k with hd
  have hdL : ∀ k, k < n → d k = Lc n μ z k := fun k hk => center_identity n μ y τt k hk
  have hR : ∑ i ∈ range n, r i * d i ^ 2 ≤ R₂ := by
    have : ∑ i ∈ range n, r i * d i ^ 2 = qt n r μ z := by
      unfold qt; apply sum_congr rfl; intro i hi; rw [hdL i (mem_range.1 hi)]
    rw [this]; exact hqz
  -- 4: level by level
  have hstep : ∀ k, k < n → ℓ k ≤ (1 + u) ^ 3 * (ℓ (k + 1) + (1 + u) ^ 2 * (r k * (|d k| + (e k + η)) ^ 2))
      + η * ((1 + u) ^ 2 * r k + (1 + u) + 1) := by
    intro k hk
    have := step_bound u η (ℓ (k + 1)) (r k) (d k) (e k) (dh k) (y k) (c k) (S k (n - 1 - k)) (p₁ k) (p₂ k) (ℓ k)
      hu hη (hℓ0 _) (hr k) rfl (hce k hk) (hdh k hk) (hp₁ k hk) (hp₂ k hk) (hℓ k hk)
    have e1 : |d k| + e k + η = |d k| + (e k + η) := by ring
    rw [e1] at this; exact this
  have hg := genuine_path_bound n u R₂ hu ℓ r d (fun i => e i + η) (fun i => η * ((1 + u) ^ 2 * r i + (1 + u) + 1))
    hr (fun i => by have := he0 i; linarith) (fun i => by have := hr i; positivity) hℓn hR hstep
  intro k hk
  refine (hg k hk).trans ?_
  have hsq : ∀ i ∈ range n, r i * (2 * Real.sqrt (R₂ / r i) * (e i + η) + (e i + η) ^ 2)
      ≤ r i * (2 * ρ i * (e i + η) + (e i + η) ^ 2) := by
    intro i hi
    have hs : Real.sqrt (R₂ / r i) ≤ ρ i := by
      rw [show ρ i = Real.sqrt (ρ i ^ 2) from (Real.sqrt_sq (hρ i hi).1).symm]
      exact Real.sqrt_le_sqrt (hρ i hi).2
    have he' : 0 ≤ e i + η := by have := he0 i; linarith
    apply mul_le_mul_of_nonneg_left _ (hr i).le
    nlinarith
  have := sum_le_sum hsq
  have hp := pow_nonneg h0 (3 * n + 2)
  nlinarith

end EEUL.SL29
