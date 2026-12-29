/-
# What holds when the numerical checker for Lemma A.2 returns `true` (ordinary proofs checked by the kernel)

From `EEULFast.SL29Num.checks I c = true` (`I` is an instance, `c` the certificate values computed by the checker),
extract the numerical hypotheses of `lemmaC` as statements about real numbers (`numHyps_of_checks`). Nothing about
the contents of the certificate values (how they were computed) is used.
`inst_path`: for an instance that passes the check, if the enumerator's computed values satisfy the rounding model,
then `ℓ̂_k < R + 1/2` at every level of the path of a point of true norm at most `R` (the branch is not cut).
-/
import EEUL.SL29.LemmaC
import EEULFast.SL29Num

namespace EEUL.SL29

open Finset EEULFast.SL29Num

/-! ## From rationals to reals -/

lemma cast_sumR (n : ℕ) (f : ℕ → ℚ) : ((sumR n f : ℚ) : ℝ) = ∑ i ∈ range n, ((f i : ℚ) : ℝ) := by
  induction n with
  | zero => simp [sumR]
  | succ n ih =>
    rw [sum_range_succ, ← ih]
    simp [sumR, List.range_succ, List.sum_append]

lemma cast_qabs (x : ℚ) : ((qabs x : ℚ) : ℝ) = |(x : ℝ)| := by
  unfold qabs
  split_ifs with h
  · have : (x : ℝ) < 0 := by exact_mod_cast h
    rw [abs_of_neg this]; push_cast; ring
  · have : (0 : ℝ) ≤ x := by
      have : ¬ x < 0 := h
      exact_mod_cast (not_lt.1 this)
    rw [abs_of_nonneg this]

lemma sum_Ico_shift (n k : ℕ) (g : ℕ → ℝ) :
    ∑ l ∈ Ico (k + 1) n, g l = ∑ i ∈ range (n - 1 - k), g (k + 1 + i) := by
  rw [sum_Ico_eq_sum_range, show n - (k + 1) = n - 1 - k by omega]

lemma allR_iff {n : ℕ} {p : ℕ → Bool} : allR n p = true ↔ ∀ i < n, p i = true := by
  simp [allR, List.all_eq_true, List.mem_range]

/-! ## Real quantities -/

def Gr (I : Inst) (i j : ℕ) : ℝ := (gq I i j : ℝ)
def rr (I : Inst) (i : ℕ) : ℝ := (rq I i : ℝ)
def μr (I : Inst) (i k : ℕ) : ℝ := (mq I i k : ℝ)
def Tr (I : Inst) (j : ℕ) : ℝ := (Tq I j : ℝ)
def Vr (c : Cert) (j k : ℕ) : ℝ := (lq c.V j k : ℝ)
def vr (v : List ℚ) (i : ℕ) : ℝ := (vq v i : ℝ)
def er (c : Cert) (k : ℕ) : ℝ := if k < nn then vr c.e k else 0

/-- Rounding units (`u = 2⁻⁵³`, `u_L = 2⁻⁶⁴`, `η = 2⁻¹⁰⁷⁵`, `η_L = 2⁻¹⁶⁴⁴⁶`). -/
def uR : ℝ := (u : ℝ)
def uLR : ℝ := (uL : ℝ)
def ηR : ℝ := (eta : ℝ)
def ηLR : ℝ := (etaL : ℝ)

lemma uR_eq : uR = 1 / 2 ^ 53 := by norm_num [uR, u, Rat.mkRat_eq_div]
lemma uLR_eq : uLR = 1 / 2 ^ 64 := by norm_num [uLR, uL, Rat.mkRat_eq_div]
set_option exponentiation.threshold 20000 in
lemma ηR_eq : ηR = 1 / 2 ^ 1075 := by norm_num [ηR, eta, Rat.mkRat_eq_div]
set_option exponentiation.threshold 20000 in
lemma ηLR_eq : ηLR = 1 / 2 ^ 16446 := by norm_num [ηLR, etaL, Rat.mkRat_eq_div]

lemma Mt_cast (I : Inst) (i k : ℕ) : Mt (μr I) i k = (mtq I i k : ℝ) := by
  unfold Mt mtq μr
  by_cases h1 : i = k <;> by_cases h2 : k < i <;> simp [h1, h2]

/-! ## Positive definiteness from `G − tI = L diag(d) Lᵀ` -/

theorem ldl_pos (n : ℕ) (G L : ℕ → ℕ → ℝ) (d : ℕ → ℝ) (t : ℝ)
    (hA : ∀ i ∈ range n, ∀ j ∈ range n, G i j - (if i = j then t else 0) = ∑ k ∈ range n, d k * L i k * L j k)
    (hd : ∀ k ∈ range n, 0 ≤ d k) (z : ℕ → ℝ) : t * nsq n z ≤ qf n G z := by
  have key : qf n G z - t * nsq n z = ∑ k ∈ range n, d k * (∑ i ∈ range n, L i k * z i) ^ 2 := by
    have h1 : qf n G z - t * nsq n z
        = ∑ i ∈ range n, ∑ j ∈ range n, (G i j - (if i = j then t else 0)) * z i * z j := by
      unfold qf nsq
      rw [mul_sum, ← sum_sub_distrib]
      apply sum_congr rfl; intro i hi
      simp only [sub_mul, sum_sub_distrib, ite_mul, zero_mul, sum_ite_eq]
      rw [if_pos hi]; ring
    rw [h1]
    have h2 : ∀ i ∈ range n, ∑ j ∈ range n, (G i j - (if i = j then t else 0)) * z i * z j
        = ∑ j ∈ range n, ∑ k ∈ range n, d k * L i k * L j k * z i * z j := by
      intro i hi; apply sum_congr rfl; intro j hj; rw [hA i hi j hj, sum_mul, sum_mul]
    calc ∑ i ∈ range n, ∑ j ∈ range n, (G i j - (if i = j then t else 0)) * z i * z j
        = ∑ i ∈ range n, ∑ j ∈ range n, ∑ k ∈ range n, d k * L i k * L j k * z i * z j := sum_congr rfl h2
      _ = ∑ i ∈ range n, ∑ k ∈ range n, ∑ j ∈ range n, d k * L i k * L j k * z i * z j :=
          sum_congr rfl fun i _ => sum_comm
      _ = ∑ k ∈ range n, ∑ i ∈ range n, ∑ j ∈ range n, d k * L i k * L j k * z i * z j := sum_comm
      _ = ∑ k ∈ range n, d k * (∑ i ∈ range n, L i k * z i) ^ 2 := by
          apply sum_congr rfl; intro k _
          rw [sq, sum_mul_sum, mul_sum]
          apply sum_congr rfl; intro i _
          rw [mul_sum]
          apply sum_congr rfl; intro j _
          ring
  have : 0 ≤ ∑ k ∈ range n, d k * (∑ i ∈ range n, L i k * z i) ^ 2 :=
    sum_nonneg fun k hk => mul_nonneg (hd k hk) (sq_nonneg _)
  linarith

/-! ## From the checks to the real hypotheses -/

/-- The numerical hypotheses of `lemmaC` (instance `I`, certificate `c`). -/
structure NumHyps (I : Inst) (c : Cert) : Prop where
  hr : ∀ i, 0 < rr I i
  hsym : ∀ i j, Gr I i j = Gr I j i
  hF : 0 ≤ (c.F : ℝ)
  ht : 0 < (I.t : ℝ)
  hE : ∑ i ∈ range nn, ∑ j ∈ range nn, (Gr I i j - Gt nn (rr I) (μr I) i j) ^ 2 ≤ (c.F : ℝ) ^ 2
  hpos : ∀ z, (I.t : ℝ) * nsq nn z ≤ qf nn (Gr I) z
  hrow : ∀ i ∈ range nn, ∑ j ∈ range nn, |Gr I i j| ≤ (c.Lam : ℝ)
  hR₁ : (I.R : ℝ) * (1 + (c.F : ℝ) / I.t) ≤ c.R1
  hs₁ : 0 ≤ (c.s1 : ℝ)
  hs₁' : (c.R1 : ℝ) ≤ (c.s1 : ℝ) ^ 2
  hs₂ : 0 ≤ (c.s2 : ℝ)
  hs₂' : (c.Lam : ℝ) + c.F ≤ (c.s2 : ℝ) ^ 2
  hδ : 0 ≤ (I.delta : ℝ)
  hR₂ : ((c.s1 : ℝ) + c.s2 * I.delta) ^ 2 ≤ c.R2
  hV : ∀ i ∈ range nn, ∀ j ∈ range nn, ∑ k ∈ range nn, Vr c j k * Mt (μr I) i k = if i = j then 1 else 0
  hD : ∀ j ∈ range nn, ∑ k ∈ range nn, Vr c j k ^ 2 / rr I k ≤ vr c.D j
  hY : ∀ j ∈ range nn, 0 ≤ vr c.Y j - Tr I j ∧ (c.R2 : ℝ) * vr c.D j ≤ (vr c.Y j - Tr I j) ^ 2
  hWT : ∀ k, k < nn → Tr I k + ∑ l ∈ Ico (k + 1) nn, Tr I l * |μr I l k| ≤ vr c.W k
  hew0 : ∀ k, k < nn → 0 ≤ vr c.ew k
  hew : ∀ k, k < nn → (1 + uR) * ((1 + uLR) ^ (2 * (nn - 1 - k)) * (3 * (nn - 1 - k : ℕ) * ηLR)
      + ((1 + uLR) ^ (2 * (nn - 1 - k)) - 1) * vr c.W k) + uR * vr c.W k + ηR ≤ vr c.ew k
  he : ∀ k, k < nn → (1 + uR) ^ (2 * (nn - 1 - k)) * (vr c.ew k + 3 * (nn - 1 - k : ℕ) * ηR)
      + ((1 + uR) ^ (2 * (nn - 1 - k)) - 1) * (vr c.W k + ∑ j ∈ Ico (k + 1) nn, |μr I j k| * vr c.Y j) ≤ er c k
  he0 : ∀ k, 0 ≤ er c k
  hρ : ∀ i ∈ range nn, 0 ≤ vr c.rho i ∧ (c.R2 : ℝ) / rr I i ≤ vr c.rho i ^ 2
  hH : (1 + uR) ^ (3 * nn + 2) * ((c.R2 : ℝ) + ∑ i ∈ range nn, rr I i * (2 * vr c.rho i * (er c i + ηR) + (er c i + ηR) ^ 2))
      + (1 + uR) ^ (3 * nn) * ∑ i ∈ range nn, ηR * ((1 + uR) ^ 2 * rr I i + (1 + uR) + 1) < (I.R : ℝ) + 1 / 2

lemma gq_out {I : Inst} (hl : I.G.length = nn) (hrow : ∀ r ∈ I.G, r.length = nn) {i j : ℕ}
    (h : ¬ (i < nn ∧ j < nn)) : gq I i j = 0 := by
  unfold gq
  by_cases hi : i < nn
  · have hj : nn ≤ j := by
      by_contra hc; exact h ⟨hi, by omega⟩
    have hi' : i < I.G.length := by omega
    have hl2 : (I.G.getD i []).length = nn := by
      rw [List.getD_eq_getElem _ _ hi']; exact hrow _ (List.getElem_mem hi')
    have hlj : (I.G.getD i []).length ≤ j := by omega
    rw [List.getD_eq_default _ _ hlj]; rfl
  · have hli : I.G.length ≤ i := by omega
    rw [List.getD_eq_default _ _ hli]; rfl

theorem numHyps_of_checks {I : Inst} {c : Cert} (h : checks I c = true) : NumHyps I c := by
  simp only [checks, chkBasic, chkForm, chkBox, chkCenter, chkTop, Bool.and_eq_true, decide_eq_true_eq,
    beq_iff_eq] at h
  simp only [and_assoc] at h
  obtain ⟨hrpos, hGl, hGr, hGs, hF, ht, hE, hL, hd, hrow, hR1, hs1, hs1', hs2, hs2', hδ, hR2, hV, hD, hY, hC, hρ,
    hH⟩ := h
  rw [allR_iff] at hGs hL hd hrow hV hD hY hC hρ
  simp only [List.all_eq_true, decide_eq_true_eq, beq_iff_eq] at hrpos hGr
  simp only [Bool.and_eq_true, decide_eq_true_eq, and_assoc] at hY hC hρ hd hrow hD
  -- reindex the sum
  have hIco : ∀ (k : ℕ) (g : ℕ → ℚ), ((sumR (nn - 1 - k) fun i => g (k + 1 + i) : ℚ) : ℝ)
      = ∑ l ∈ Ico (k + 1) nn, (g l : ℝ) := by
    intro k g; rw [cast_sumR, sum_Ico_shift]
  have hGt : ∀ i j, Gt nn (rr I) (μr I) i j = ((sumR nn fun k => rq I k * mtq I i k * mtq I j k : ℚ) : ℝ) := by
    intro i j; unfold Gt; rw [cast_sumR]; apply sum_congr rfl; intro k _; simp [rr, Mt_cast]
  refine
    { hr := ?_, hsym := ?_, hF := by exact_mod_cast hF, ht := by exact_mod_cast ht, hE := ?_, hpos := ?_,
      hrow := ?_, hR₁ := ?_, hs₁ := by exact_mod_cast hs1, hs₁' := by exact_mod_cast hs1',
      hs₂ := by exact_mod_cast hs2, hs₂' := by exact_mod_cast hs2', hδ := by exact_mod_cast hδ,
      hR₂ := by exact_mod_cast hR2, hV := ?_, hD := ?_, hY := ?_, hWT := ?_, hew0 := ?_, hew := ?_, he := ?_,
      he0 := ?_, hρ := ?_, hH := ?_ }
  · intro i
    unfold rr rq
    rcases hx : I.r[i]? with _ | x
    · rw [List.getD_eq_getElem?_getD, hx]; norm_num
    · rw [List.getD_eq_getElem?_getD, hx, Option.getD_some]
      exact_mod_cast hrpos x (List.mem_of_getElem? hx)
  · intro i j
    unfold Gr
    by_cases hij : i < nn ∧ j < nn
    · have := (allR_iff.1 (hGs i hij.1)) j hij.2
      simp only [beq_iff_eq] at this
      rw [this]
    · rw [gq_out hGl hGr hij, gq_out hGl hGr (by omega)]
  · have := (Rat.cast_le (K := ℝ)).2 hE
    rw [cast_sumR] at this
    simp only [cast_sumR, Rat.cast_pow, Rat.cast_sub] at this
    convert this using 3 with i _ j _
    rw [hGt, cast_sumR]; rfl
  · intro z
    refine ldl_pos nn (Gr I) (fun i k => (lq c.L i k : ℝ)) (fun k => (vq c.d k : ℝ)) (I.t : ℝ) ?_ ?_ z
    · intro i hi j hj
      have := (allR_iff.1 (hL i (mem_range.1 hi))) j (mem_range.1 hj)
      simp only [beq_iff_eq] at this
      have := congrArg (fun q : ℚ => (q : ℝ)) this
      simp only [cast_sumR, Rat.cast_sub, Rat.cast_mul] at this
      rw [← this]; unfold Gr; split_ifs <;> simp
    · intro k hk; exact_mod_cast hd k (mem_range.1 hk)
  · intro i hi
    have := (Rat.cast_le (K := ℝ)).2 (hrow i (mem_range.1 hi))
    simp only [cast_sumR, cast_qabs] at this
    exact this
  · have := (Rat.cast_le (K := ℝ)).2 hR1
    push_cast at this; exact this
  · intro i hi j hj
    have := (allR_iff.1 (hV i (mem_range.1 hi))) j (mem_range.1 hj)
    simp only [beq_iff_eq] at this
    have := congrArg (fun q : ℚ => (q : ℝ)) this
    simp only [cast_sumR, Rat.cast_mul] at this
    simp only [Vr, Mt_cast, this]
    split_ifs <;> simp
  · intro j hj
    have := (Rat.cast_le (K := ℝ)).2 (hD j (mem_range.1 hj))
    simp only [cast_sumR, Rat.cast_div, Rat.cast_pow] at this
    exact this
  · intro j hj
    obtain ⟨h1, h2⟩ := hY j (mem_range.1 hj)
    exact ⟨by have := (Rat.cast_le (K := ℝ)).2 h1; push_cast at this; exact this,
      by have := (Rat.cast_le (K := ℝ)).2 h2; push_cast at this; exact this⟩
  · intro k hk
    have := (Rat.cast_le (K := ℝ)).2 (hC k hk).1
    rw [Rat.cast_add, hIco k (fun l => Tq I l * qabs (mq I l k))] at this
    simp only [Rat.cast_mul, cast_qabs] at this
    exact this
  · intro k hk; show (0 : ℝ) ≤ ((vq c.ew k : ℚ) : ℝ); exact_mod_cast (hC k hk).2.1
  · intro k hk
    have := (Rat.cast_le (K := ℝ)).2 (hC k hk).2.2.1
    push_cast at this; exact this
  · intro k hk
    have := (Rat.cast_le (K := ℝ)).2 (hC k hk).2.2.2.1
    simp only [Rat.cast_add, Rat.cast_mul, Rat.cast_sub, Rat.cast_pow, Rat.cast_one, Rat.cast_natCast,
      Rat.cast_ofNat] at this
    rw [hIco k (fun l => qabs (mq I l k) * vq c.Y l)] at this
    simp only [Rat.cast_mul, cast_qabs] at this
    simp only [er, hk, ite_true]
    exact this
  · intro k
    unfold er; split_ifs with hk
    · show (0 : ℝ) ≤ ((vq c.e k : ℚ) : ℝ); exact_mod_cast (hC k hk).2.2.2.2
    · exact le_rfl
  · intro i hi
    obtain ⟨h1, h2⟩ := hρ i (mem_range.1 hi)
    exact ⟨show (0 : ℝ) ≤ ((vq c.rho i : ℚ) : ℝ) by exact_mod_cast h1,
      by have := (Rat.cast_le (K := ℝ)).2 h2; push_cast at this; exact this⟩
  · have := (Rat.cast_lt (K := ℝ)).2 hH
    have he : ∀ i ∈ range nn, er c i = vr c.e i := fun i hi => by simp [er, mem_range.1 hi]
    rw [sum_congr rfl (fun i hi => by rw [he i hi])]
    simp only [cast_sumR, Rat.cast_add, Rat.cast_mul, Rat.cast_pow, Rat.cast_one, Rat.cast_ofNat,
      Rat.cast_intCast, Rat.cast_div] at this
    exact this

/-! ## The enumerator's computed values and the rounding model -/

/-- The values the enumerator computes along the path of the point `y` (real numbers; no floating-point numbers
appear). `what k`: the GSO coordinate `ŵ_k` of the target; `S k i`: intermediate center values at level `k`
(`S k (n−1−k)` is the center); `Q k i`: the subtracted terms; `ℓ k`: partial sum; `dh k`: `d̂_k`;
`p₁ k`: `d̂_k²`; `p₂ k`: `d̂_k² r_k`. -/
structure Run where
  what : ℕ → ℝ
  S : ℕ → ℕ → ℝ
  Q : ℕ → ℕ → ℝ
  ℓ : ℕ → ℝ
  dh : ℕ → ℝ
  p₁ : ℕ → ℝ
  p₂ : ℕ → ℝ

/-- The computation along the path satisfies the standard rounding model `|fl(x) − x| ≤ u|x| + η`
(`u = 2⁻⁵³`, `η = 2⁻¹⁰⁷⁵`). -/
structure PathOK (n : ℕ) (μ : ℕ → ℕ → ℝ) (r : ℕ → ℝ) (y : ℕ → ℝ) (X : Run) : Prop where
  hS0 : ∀ k, X.S k 0 = X.what k
  hQ : ∀ k, k < n → ∀ i, i < n - 1 - k →
    |X.Q k i - (-(μ (n - 1 - i) k * y (n - 1 - i)))| ≤ uR * |μ (n - 1 - i) k * y (n - 1 - i)| + ηR
  hSS : ∀ k, k < n → ∀ i, i < n - 1 - k → |X.S k (i + 1) - (X.S k i + X.Q k i)| ≤ uR * |X.S k i + X.Q k i| + ηR
  hℓn : X.ℓ n = 0
  hℓ0 : ∀ k, 0 ≤ X.ℓ k
  hdh : ∀ k, k < n → |X.dh k| ≤ (1 + uR) * |y k - X.S k (n - 1 - k)| + ηR
  hp₁ : ∀ k, k < n → X.p₁ k ≤ (1 + uR) * (X.dh k * X.dh k) + ηR
  hp₂ : ∀ k, k < n → X.p₂ k ≤ (1 + uR) * (X.p₁ k * r k) + ηR
  hℓ : ∀ k, k < n → X.ℓ k ≤ (1 + uR) * (X.ℓ (k + 1) + X.p₂ k) + ηR

/-- Computation of the target's GSO coordinates `ŵ` (`set_target` in mode C: sum in long double, then round to
double). -/
structure WtRun where
  S : ℕ → ℕ → ℝ
  Q : ℕ → ℕ → ℝ
  x : ℕ → ℝ

structure WtOK (n : ℕ) (μ : ℕ → ℕ → ℝ) (τt : ℕ → ℝ) (X : Run) (W : WtRun) : Prop where
  hS0 : ∀ k, W.S k 0 = τt k
  hQ : ∀ k, k < n → ∀ i, i < n - 1 - k →
    |W.Q k i - τt (k + 1 + i) * μ (k + 1 + i) k| ≤ uLR * |τt (k + 1 + i) * μ (k + 1 + i) k| + ηLR
  hS : ∀ k, k < n → ∀ i, i < n - 1 - k → |W.S k (i + 1) - (W.S k i + W.Q k i)| ≤ uLR * |W.S k i + W.Q k i| + ηLR
  hx : ∀ k, k < n → |W.x k - W.S k (n - 1 - k)| ≤ uR * |W.S k (n - 1 - k)| + ηR
  hwhat : ∀ k, k < n → X.what k = -W.x k

lemma uR_nonneg : 0 ≤ uR := by rw [uR_eq]; positivity
lemma uR_le_one : uR ≤ 1 := by rw [uR_eq]; norm_num
lemma uLR_nonneg : 0 ≤ uLR := by rw [uLR_eq]; positivity
lemma uLR_le_one : uLR ≤ 1 := by rw [uLR_eq]; norm_num
lemma ηR_nonneg : 0 ≤ ηR := Rat.cast_nonneg.2 (Rat.mkRat_nonneg (by norm_num) _)
lemma ηLR_nonneg : 0 ≤ ηLR := Rat.cast_nonneg.2 (Rat.mkRat_nonneg (by norm_num) _)

/-- Shape of the error of the target computation (the conclusion of `wt_err`, for general `A`). -/
def WtBound (n : ℕ) (μ : ℕ → ℕ → ℝ) (τt : ℕ → ℝ) (X : Run) : Prop :=
  ∀ k, k < n → ∀ A : ℝ, |τt k| + ∑ l ∈ Ico (k + 1) n, |τt l * μ l k| ≤ A →
    |X.what k - (-(τt k + ∑ l ∈ Ico (k + 1) n, τt l * μ l k))|
      ≤ (1 + uR) * ((1 + uLR) ^ (2 * (n - 1 - k)) * (3 * (n - 1 - k : ℕ) * ηLR)
        + ((1 + uLR) ^ (2 * (n - 1 - k)) - 1) * A) + uR * A + ηR

lemma wtBound_of_ok {n : ℕ} {μ : ℕ → ℕ → ℝ} {τt : ℕ → ℝ} {X : Run} {W : WtRun} (h : WtOK n μ τt X W) :
    WtBound n μ τt X := by
  intro k hk A hA
  exact wt_err n k hk uLR ηLR uR ηR uLR_nonneg uLR_le_one ηLR_nonneg uR_nonneg ηR_nonneg μ τt (W.S k) (W.Q k)
    (W.x k) (X.what k) A (h.hS0 k) (h.hQ k hk) (h.hS k hk) (h.hx k hk) (h.hwhat k hk) hA

/-- Modes T and N (no target, `ŵ = 0`). -/
lemma wtBound_zero {n : ℕ} {μ : ℕ → ℕ → ℝ} {X : Run} (h : ∀ k, X.what k = 0) : WtBound n μ (fun _ => 0) X := by
  intro k _ A hA
  simp only [h, zero_mul, sum_const_zero, add_zero, neg_zero, sub_zero, abs_zero] at hA ⊢
  have h1 : 0 ≤ (1 + uLR) ^ (2 * (n - 1 - k)) - 1 := by
    have := one_le_pow₀ (n := 2 * (n - 1 - k)) (show (1 : ℝ) ≤ 1 + uLR by linarith [uLR_nonneg]); linarith
  have h2 : 0 ≤ (1 + uLR) ^ (2 * (n - 1 - k)) * (3 * (n - 1 - k : ℕ) * ηLR) :=
    mul_nonneg (pow_nonneg (add_nonneg zero_le_one uLR_nonneg) _)
      (mul_nonneg (mul_nonneg (by norm_num : (0 : ℝ) ≤ 3) (Nat.cast_nonneg _)) ηLR_nonneg)
  have h3 : 0 ≤ ((1 + uLR) ^ (2 * (n - 1 - k)) - 1) * A := mul_nonneg h1 hA
  have h4 : 0 ≤ uR * A := mul_nonneg uR_nonneg hA
  have : 0 ≤ (1 + uR) * ((1 + uLR) ^ (2 * (n - 1 - k)) * (3 * (n - 1 - k : ℕ) * ηLR)
      + ((1 + uLR) ^ (2 * (n - 1 - k)) - 1) * A) := mul_nonneg (add_nonneg zero_le_one uR_nonneg) (add_nonneg h2 h3)
  have h5 := ηR_nonneg
  linarith

/-- **For an instance that passes the check, the path of a point of true norm at most `R` is not cut.** -/
theorem inst_path (I : Inst) (hI : instCheck I = true)
    (τ τt : ℕ → ℝ) (hT : ∀ j ∈ range nn, |τt j| ≤ Tr I j)
    (hδτ : nsq nn (fun i => τt i - τ i) ≤ (I.delta : ℝ) ^ 2)
    (y : ℕ → ℝ) (hy : qf nn (Gr I) (fun i => y i + τ i) ≤ I.R)
    (X : Run) (hX : PathOK nn (μr I) (rr I) y X) (hw : WtBound nn (μr I) τt X) :
    ∀ k, k ≤ nn → X.ℓ k < (I.R : ℝ) + 1 / 2 := by
  have H := numHyps_of_checks hI
  set c := cert I
  have hA : ∀ k, k < nn → |τt k| + ∑ l ∈ Ico (k + 1) nn, |τt l * μr I l k| ≤ vr c.W k := by
    intro k hk
    have h1 : |τt k| ≤ Tr I k := hT k (mem_range.2 hk)
    have h2 : ∑ l ∈ Ico (k + 1) nn, |τt l * μr I l k| ≤ ∑ l ∈ Ico (k + 1) nn, Tr I l * |μr I l k| := by
      apply sum_le_sum; intro l hl; rw [abs_mul]
      exact mul_le_mul_of_nonneg_right (hT l (by simp only [mem_Ico] at hl; exact mem_range.2 hl.2)) (abs_nonneg _)
    have := H.hWT k hk; linarith
  have hwk : ∀ k, k < nn → |X.what k - (-(τt k + ∑ l ∈ Ico (k + 1) nn, τt l * μr I l k))| ≤ vr c.ew k :=
    fun k hk => (hw k hk _ (hA k hk)).trans (H.hew k hk)
  have hW : ∀ k, k < nn → |(-(τt k + ∑ l ∈ Ico (k + 1) nn, τt l * μr I l k))| ≤ vr c.W k := by
    intro k hk
    rw [abs_neg]
    refine (abs_add_le _ _).trans ?_
    have := abs_sum_le_sum_abs (fun l => τt l * μr I l k) (Ico (k + 1) nn)
    have := hA k hk; linarith
  have hb := lemmaC nn (Gr I) (rr I) (μr I) H.hr H.hsym uR ηR uR_nonneg uR_le_one ηR_nonneg
    c.F I.t c.Lam I.R I.delta c.R1 c.s1 c.s2 c.R2 H.hF H.ht H.hE H.hpos H.hrow H.hR₁ H.hs₁ H.hs₁' H.hs₂ H.hs₂'
    H.hδ H.hR₂ (Vr c) (vr c.D) (Tr I) (vr c.Y) H.hV H.hD H.hY τ τt hT hδτ y hy
    X.what (vr c.ew) (vr c.W) (er c) X.S X.Q hX.hS0 hwk hW hX.hQ hX.hSS H.he H.he0
    X.ℓ X.dh X.p₁ X.p₂ hX.hℓn hX.hℓ0 hX.hdh hX.hp₁ hX.hp₂ hX.hℓ (vr c.rho) H.hρ
  intro k hk
  exact (hb k hk).trans_lt H.hH

end EEUL.SL29
