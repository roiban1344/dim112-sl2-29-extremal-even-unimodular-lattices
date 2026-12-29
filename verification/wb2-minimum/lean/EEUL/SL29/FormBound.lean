/-
# Parts 1 and 2 of Lemma A.2 (Lean `lemmaC`): form error and coordinate box

Compare the quadratic form defined by the enumerator's GSO values `r_k > 0`, `μ_{ik}` (`i > k`),
  `q̃(z) = Σ_k r_k L_k(z)²`, `L_k(z) = Σ_i M_{ik} z_i = z_k + Σ_{i>k} μ_{ik} z_i` (`M` is the unit lower-triangular matrix of `μ`),
with the true quadratic form `q(z) = Σ_{ij} G_{ij} z_i z_j`. `E = G − G̃` (`G̃_{ij} = Σ_k r_k M_{ik} M_{jk}`).
Indices are in `ℕ`, and sums run over `range n` (`n = 56`). Matrices are `ℕ → ℕ → ℝ`.

- `qt_eq_qf`: `q̃ = z G̃ zᵀ`.
- `frob_bound`: if `Σ E_{ij}² ≤ F²`, then `|z E zᵀ| ≤ F |z|²`.
- `gersh_bound`: if `G` is symmetric and each row has `Σ_j |G_{ij}| ≤ Λ`, then `q(w) ≤ Λ |w|²`.
- `qt_le_R1`: from `t |z|² ≤ q(z)` (`G − tI` positive semidefinite) and `q(z) ≤ R`, `q̃(z) ≤ R (1 + F/t)`.
- `qt_le_lam`: `q̃(w) ≤ (Λ + F) |w|²`.
- `qt_add_le`: `q̃(a + b) ≤ (√q̃(a) + √q̃(b))²` (Minkowski).
- `coord_bound`: if `V` satisfies `Σ_k V_{jk} M_{ik} = [i = j]` and `Σ_k V_{jk}²/r_k ≤ D_j`, then `z_j² ≤ D_j q̃(z)`
  (`V = (Mᵀ)⁻¹` is the inverse of a unit upper-triangular matrix and has dyadic rational entries; this avoids
  handling matrix inverses in Lean).
- `Lc_eq`, `center_identity`: `y_k − c_k = L_k(y + τ̃)` (`c_k = w_k − Σ_{j>k} μ_{jk} y_j`,
  `w_k = −(τ̃_k + Σ_{l>k} τ̃_l μ_{lk})`). Hence `Σ_k r_k d_k² = q̃(y + τ̃)`.
-/
import Mathlib

namespace EEUL.SL29

open Finset

/-- The unit lower-triangular matrix of `μ` (row `i`, column `k`). -/
def Mt (μ : ℕ → ℕ → ℝ) (i k : ℕ) : ℝ := if i = k then 1 else if k < i then μ i k else 0

def Lc (n : ℕ) (μ : ℕ → ℕ → ℝ) (z : ℕ → ℝ) (k : ℕ) : ℝ := ∑ i ∈ range n, Mt μ i k * z i

def qt (n : ℕ) (r : ℕ → ℝ) (μ : ℕ → ℕ → ℝ) (z : ℕ → ℝ) : ℝ := ∑ k ∈ range n, r k * Lc n μ z k ^ 2

def qf (n : ℕ) (G : ℕ → ℕ → ℝ) (z : ℕ → ℝ) : ℝ := ∑ i ∈ range n, ∑ j ∈ range n, G i j * z i * z j

def Gt (n : ℕ) (r : ℕ → ℝ) (μ : ℕ → ℕ → ℝ) (i j : ℕ) : ℝ := ∑ k ∈ range n, r k * Mt μ i k * Mt μ j k

def nsq (n : ℕ) (z : ℕ → ℝ) : ℝ := ∑ i ∈ range n, z i ^ 2

lemma nsq_nonneg (n : ℕ) (z : ℕ → ℝ) : 0 ≤ nsq n z := sum_nonneg fun i _ => sq_nonneg _

lemma qt_nonneg (n : ℕ) (r : ℕ → ℝ) (μ : ℕ → ℕ → ℝ) (hr : ∀ i, 0 < r i) (z : ℕ → ℝ) : 0 ≤ qt n r μ z :=
  sum_nonneg fun k _ => by have := hr k; positivity

lemma qt_eq_qf (n : ℕ) (r : ℕ → ℝ) (μ : ℕ → ℕ → ℝ) (z : ℕ → ℝ) : qt n r μ z = qf n (Gt n r μ) z := by
  unfold qt qf Gt Lc
  simp_rw [sq, sum_mul, mul_sum]
  rw [sum_comm]
  apply sum_congr rfl; intro _ _
  rw [sum_comm]
  apply sum_congr rfl; intro j _
  apply sum_congr rfl; intro k _
  ring

lemma qf_sub (n : ℕ) (G H : ℕ → ℕ → ℝ) (z : ℕ → ℝ) :
    qf n (fun i j => G i j - H i j) z = qf n G z - qf n H z := by
  unfold qf; rw [← sum_sub_distrib]; apply sum_congr rfl; intro i _
  rw [← sum_sub_distrib]; apply sum_congr rfl; intro j _; ring

/-- Bound by the Frobenius norm (Cauchy–Schwarz). -/
theorem frob_bound (n : ℕ) (E : ℕ → ℕ → ℝ) (F : ℝ) (hF : 0 ≤ F)
    (hE : ∑ i ∈ range n, ∑ j ∈ range n, E i j ^ 2 ≤ F ^ 2) (z : ℕ → ℝ) :
    |qf n E z| ≤ F * nsq n z := by
  have hcs : (qf n E z) ^ 2 ≤ (∑ i ∈ range n, ∑ j ∈ range n, E i j ^ 2) * (nsq n z) ^ 2 := by
    unfold qf nsq
    rw [← sum_product', ← sum_product']
    have h := sum_mul_sq_le_sq_mul_sq (range n ×ˢ range n) (fun p => E p.1 p.2) (fun p => z p.1 * z p.2)
    have hz : ∑ p ∈ range n ×ˢ range n, (z p.1 * z p.2) ^ 2 = (∑ i ∈ range n, z i ^ 2) ^ 2 := by
      rw [sum_product, sq, sum_mul_sum]; apply sum_congr rfl; intro i _; apply sum_congr rfl; intro j _; ring
    rw [hz] at h
    have he : ∀ p : ℕ × ℕ, E p.1 p.2 * z p.1 * z p.2 = E p.1 p.2 * (z p.1 * z p.2) := fun p => by ring
    simp_rw [he]
    exact h
  have hn := nsq_nonneg n z
  have h2 : |qf n E z| ^ 2 ≤ (F * nsq n z) ^ 2 := by
    rw [sq_abs, mul_pow]
    exact hcs.trans (mul_le_mul_of_nonneg_right hE (sq_nonneg _))
  exact (pow_le_pow_iff_left₀ (abs_nonneg _) (by positivity) (by norm_num)).1 h2

/-- Gershgorin (quadratic form of a symmetric matrix). -/
theorem gersh_bound (n : ℕ) (G : ℕ → ℕ → ℝ) (Λ : ℝ) (hsym : ∀ i j, G i j = G j i)
    (hrow : ∀ i ∈ range n, ∑ j ∈ range n, |G i j| ≤ Λ) (w : ℕ → ℝ) :
    qf n G w ≤ Λ * nsq n w := by
  have hterm : ∀ i j, G i j * w i * w j ≤ |G i j| * (w i ^ 2 + w j ^ 2) / 2 := by
    intro i j
    have h1 : G i j * w i * w j ≤ |G i j| * |w i * w j| := by
      calc G i j * w i * w j = G i j * (w i * w j) := by ring
        _ ≤ |G i j * (w i * w j)| := le_abs_self _
        _ = |G i j| * |w i * w j| := abs_mul _ _
    have h2 : |w i * w j| ≤ (w i ^ 2 + w j ^ 2) / 2 := by
      rw [abs_mul]; have := sq_nonneg (|w i| - |w j|); rw [← sq_abs (w i), ← sq_abs (w j)]; nlinarith
    calc G i j * w i * w j ≤ |G i j| * |w i * w j| := h1
      _ ≤ |G i j| * ((w i ^ 2 + w j ^ 2) / 2) := mul_le_mul_of_nonneg_left h2 (abs_nonneg _)
      _ = |G i j| * (w i ^ 2 + w j ^ 2) / 2 := by ring
  have hsplit : ∑ i ∈ range n, ∑ j ∈ range n, |G i j| * (w i ^ 2 + w j ^ 2) / 2
      = ∑ i ∈ range n, w i ^ 2 * ∑ j ∈ range n, |G i j| := by
    have e1 : ∀ i j, |G i j| * (w i ^ 2 + w j ^ 2) / 2 = |G i j| * w i ^ 2 / 2 + |G i j| * w j ^ 2 / 2 := by
      intro i j; ring
    rw [sum_congr rfl (fun i _ => sum_congr rfl (fun j _ => e1 i j))]
    simp only [sum_add_distrib]
    have hs : ∑ i ∈ range n, ∑ j ∈ range n, |G i j| * w j ^ 2 / 2
        = ∑ i ∈ range n, ∑ j ∈ range n, |G i j| * w i ^ 2 / 2 := by
      rw [sum_comm]; apply sum_congr rfl; intro i _; apply sum_congr rfl; intro j _; rw [hsym]
    rw [hs]
    calc ∑ i ∈ range n, ∑ j ∈ range n, |G i j| * w i ^ 2 / 2 + ∑ i ∈ range n, ∑ j ∈ range n, |G i j| * w i ^ 2 / 2
        = 2 * ∑ i ∈ range n, ∑ j ∈ range n, |G i j| * w i ^ 2 / 2 := by ring
      _ = ∑ i ∈ range n, w i ^ 2 * ∑ j ∈ range n, |G i j| := by
        rw [mul_sum]; apply sum_congr rfl; intro i _; rw [mul_sum, mul_sum]; apply sum_congr rfl; intro j _; ring
  unfold qf nsq
  calc ∑ i ∈ range n, ∑ j ∈ range n, G i j * w i * w j
      ≤ ∑ i ∈ range n, ∑ j ∈ range n, |G i j| * (w i ^ 2 + w j ^ 2) / 2 :=
        sum_le_sum fun i _ => sum_le_sum fun j _ => hterm i j
    _ = ∑ i ∈ range n, w i ^ 2 * ∑ j ∈ range n, |G i j| := hsplit
    _ ≤ ∑ i ∈ range n, w i ^ 2 * Λ := sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hrow i hi) (sq_nonneg _)
    _ = Λ * ∑ i ∈ range n, w i ^ 2 := by rw [← sum_mul]; ring

/-- Lemma A.2, part 1, first half: `q̃(z) ≤ R(1 + F/t)`. -/
theorem qt_le_R1 (n : ℕ) (G : ℕ → ℕ → ℝ) (r : ℕ → ℝ) (μ : ℕ → ℕ → ℝ) (F t R : ℝ) (hF : 0 ≤ F) (ht : 0 < t)
    (hE : ∑ i ∈ range n, ∑ j ∈ range n, (G i j - Gt n r μ i j) ^ 2 ≤ F ^ 2)
    (hpos : ∀ z, t * nsq n z ≤ qf n G z) (z : ℕ → ℝ) (hz : qf n G z ≤ R) :
    qt n r μ z ≤ R * (1 + F / t) := by
  have hf := frob_bound n (fun i j => G i j - Gt n r μ i j) F hF hE z
  rw [qf_sub, ← qt_eq_qf] at hf
  have hp := hpos z
  have hn : nsq n z ≤ qf n G z / t := by rw [le_div_iff₀ ht]; linarith
  have h1 : qt n r μ z ≤ qf n G z + F * nsq n z := by have := neg_abs_le (qf n G z - qt n r μ z); linarith
  have h2 : F * nsq n z ≤ F * (qf n G z / t) := mul_le_mul_of_nonneg_left hn hF
  have hq0 : 0 ≤ qf n G z := (mul_nonneg ht.le (nsq_nonneg n z)).trans hp
  have h3 : qf n G z + F * (qf n G z / t) = qf n G z * (1 + F / t) := by ring
  have h4 : qf n G z * (1 + F / t) ≤ R * (1 + F / t) :=
    mul_le_mul_of_nonneg_right hz (by positivity)
  linarith

/-- Ingredient for the second half of Lemma A.2, part 1: `q̃(w) ≤ (Λ + F)|w|²`. -/
theorem qt_le_lam (n : ℕ) (G : ℕ → ℕ → ℝ) (r : ℕ → ℝ) (μ : ℕ → ℕ → ℝ) (F Λ : ℝ) (hF : 0 ≤ F)
    (hE : ∑ i ∈ range n, ∑ j ∈ range n, (G i j - Gt n r μ i j) ^ 2 ≤ F ^ 2)
    (hsym : ∀ i j, G i j = G j i) (hrow : ∀ i ∈ range n, ∑ j ∈ range n, |G i j| ≤ Λ) (w : ℕ → ℝ) :
    qt n r μ w ≤ (Λ + F) * nsq n w := by
  have hf := frob_bound n (fun i j => G i j - Gt n r μ i j) F hF hE w
  rw [qf_sub, ← qt_eq_qf] at hf
  have hg := gersh_bound n G Λ hsym hrow w
  have := neg_abs_le (qf n G w - qt n r μ w)
  nlinarith

lemma Lc_add (n : ℕ) (μ : ℕ → ℕ → ℝ) (a b : ℕ → ℝ) (k : ℕ) :
    Lc n μ (fun i => a i + b i) k = Lc n μ a k + Lc n μ b k := by
  unfold Lc; rw [← sum_add_distrib]; apply sum_congr rfl; intro i _; ring

/-- Minkowski: `q̃(a + b) ≤ (√q̃(a) + √q̃(b))²`. -/
theorem qt_add_le (n : ℕ) (r : ℕ → ℝ) (μ : ℕ → ℕ → ℝ) (hr : ∀ i, 0 < r i) (a b : ℕ → ℝ) :
    qt n r μ (fun i => a i + b i) ≤ (Real.sqrt (qt n r μ a) + Real.sqrt (qt n r μ b)) ^ 2 := by
  set f : ℕ → ℝ := fun k => Real.sqrt (r k) * Lc n μ a k
  set g : ℕ → ℝ := fun k => Real.sqrt (r k) * Lc n μ b k
  have hsq : ∀ k, Real.sqrt (r k) ^ 2 = r k := fun k => Real.sq_sqrt (hr k).le
  have hA : qt n r μ a = ∑ k ∈ range n, f k ^ 2 := by
    unfold qt; apply sum_congr rfl; intro k _; simp only [f, mul_pow, hsq]
  have hB : qt n r μ b = ∑ k ∈ range n, g k ^ 2 := by
    unfold qt; apply sum_congr rfl; intro k _; simp only [g, mul_pow, hsq]
  have hAB : qt n r μ (fun i => a i + b i) = ∑ k ∈ range n, f k ^ 2 + 2 * ∑ k ∈ range n, f k * g k
      + ∑ k ∈ range n, g k ^ 2 := by
    unfold qt; simp_rw [Lc_add, mul_sum, ← sum_add_distrib]; apply sum_congr rfl; intro k _
    simp only [f, g]; rw [mul_pow, mul_pow, hsq]; ring_nf; rw [hsq]; ring
  have hcs := Real.sum_mul_le_sqrt_mul_sqrt (range n) f g
  rw [hAB, ← hA, ← hB]
  have h1 := Real.sq_sqrt (qt_nonneg n r μ hr a)
  have h2 := Real.sq_sqrt (qt_nonneg n r μ hr b)
  rw [← hA, ← hB] at hcs
  nlinarith [Real.sqrt_nonneg (qt n r μ a), Real.sqrt_nonneg (qt n r μ b)]

/-- Lemma A.2, part 2: the coordinate box. `V` is a left inverse of `Mᵀ` (a certificate). -/
theorem coord_bound (n : ℕ) (r : ℕ → ℝ) (μ : ℕ → ℕ → ℝ) (hr : ∀ i, 0 < r i) (V : ℕ → ℕ → ℝ) (D : ℝ)
    (hV : ∀ i ∈ range n, ∀ j ∈ range n, ∑ k ∈ range n, V j k * Mt μ i k = if i = j then 1 else 0)
    (j : ℕ) (hj : j ∈ range n) (hD : ∑ k ∈ range n, V j k ^ 2 / r k ≤ D) (z : ℕ → ℝ) :
    z j ^ 2 ≤ D * qt n r μ z := by
  have hz : z j = ∑ k ∈ range n, V j k * Lc n μ z k := by
    unfold Lc
    simp_rw [mul_sum]
    rw [sum_comm]
    have : ∀ i ∈ range n, ∑ k ∈ range n, V j k * (Mt μ i k * z i) = (if i = j then 1 else 0) * z i := by
      intro i hi; rw [← hV i hi j hj, sum_mul]; apply sum_congr rfl; intro k _; ring
    rw [sum_congr rfl this]
    simp [hj]
  have hsq : ∀ k, Real.sqrt (r k) ^ 2 = r k := fun k => Real.sq_sqrt (hr k).le
  have hne : ∀ k, Real.sqrt (r k) ≠ 0 := fun k => (Real.sqrt_pos.2 (hr k)).ne'
  have h := sum_mul_sq_le_sq_mul_sq (range n) (fun k => V j k / Real.sqrt (r k))
    (fun k => Real.sqrt (r k) * Lc n μ z k)
  have e1 : ∑ k ∈ range n, V j k / Real.sqrt (r k) * (Real.sqrt (r k) * Lc n μ z k)
      = ∑ k ∈ range n, V j k * Lc n μ z k := by
    apply sum_congr rfl; intro k _; field_simp [hne k]
  have e2 : ∑ k ∈ range n, (V j k / Real.sqrt (r k)) ^ 2 = ∑ k ∈ range n, V j k ^ 2 / r k := by
    apply sum_congr rfl; intro k _; rw [div_pow, hsq]
  have e3 : ∑ k ∈ range n, (Real.sqrt (r k) * Lc n μ z k) ^ 2 = qt n r μ z := by
    unfold qt; apply sum_congr rfl; intro k _; rw [mul_pow, hsq]
  rw [e1, e2, e3, ← hz] at h
  exact h.trans (mul_le_mul_of_nonneg_right hD (qt_nonneg n r μ hr z))

/-- `L_k(z) = z_k + Σ_{k < i < n} μ_{ik} z_i`. -/
lemma Lc_eq (n : ℕ) (μ : ℕ → ℕ → ℝ) (z : ℕ → ℝ) (k : ℕ) (hk : k < n) :
    Lc n μ z k = z k + ∑ i ∈ Ico (k + 1) n, μ i k * z i := by
  unfold Lc
  rw [range_eq_Ico, ← sum_Ico_consecutive _ (Nat.zero_le k) hk.le, sum_eq_sum_Ico_succ_bot hk]
  have h0 : ∑ i ∈ Ico 0 k, Mt μ i k * z i = 0 := by
    apply sum_eq_zero; intro i hi; simp only [mem_Ico] at hi
    simp [Mt, show i ≠ k by omega, show ¬ k < i by omega]
  have h1 : ∑ i ∈ Ico (k + 1) n, Mt μ i k * z i = ∑ i ∈ Ico (k + 1) n, μ i k * z i := by
    apply sum_congr rfl; intro i hi; simp only [mem_Ico] at hi
    simp [Mt, show i ≠ k by omega, show k < i by omega]
  rw [h0, h1]; simp [Mt]

/-- Center identity: `y_k − c_k = L_k(y + τ̃)`. -/
theorem center_identity (n : ℕ) (μ : ℕ → ℕ → ℝ) (y τ : ℕ → ℝ) (k : ℕ) (hk : k < n) :
    y k - ((-(τ k + ∑ l ∈ Ico (k + 1) n, τ l * μ l k)) - ∑ j ∈ Ico (k + 1) n, μ j k * y j)
      = Lc n μ (fun i => y i + τ i) k := by
  rw [Lc_eq n μ _ k hk]
  have : ∑ i ∈ Ico (k + 1) n, μ i k * (y i + τ i)
      = ∑ j ∈ Ico (k + 1) n, μ j k * y j + ∑ l ∈ Ico (k + 1) n, τ l * μ l k := by
    rw [← sum_add_distrib]; apply sum_congr rfl; intro i _; ring
  rw [this]; ring

end EEUL.SL29
