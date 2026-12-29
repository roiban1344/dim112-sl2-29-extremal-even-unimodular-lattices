/-
# Assembly of the numerical part: in the three enumerator runs (T, N, C), the path of a genuine point is not cut (ordinary proofs checked by the kernel)

Restates `inst_path` (`NumSound.lean`) in terms of the Gram matrices of the enumerator's input files
(`certificates/Wb2/inputs/T116.in`, `certificates/Wb2/inputs/Mprime.in`) and of `B₀`.
The results of the checkers (`checkT`, `checkN`, `checkGroups`, `tauOK` are `true`) are taken as hypotheses (the
theorems established by running compiled code are supplied in `EEUL/Native/SL29Num.lean`).

- `T_path`: for an integer point `y` with `q(y) ≤ 116` for the Gram matrix `GT` of `T116.in`, `ℓ̂_k < 116 + 1/2` at
  every level of its path.
- `N_path`: the same for points with `q(y) ≤ 232` for the Gram matrix `GN` of `Mprime.in` (`232 + 1/2`).
- `C_path`: for closest-vector target `i` of a lattice (representative `t_i` in `B₀`, radius `r_i`), if
  `q_b(t_i + y·NN) ≤ r_i`, then `ℓ̂_k < r_i + 1/2` at every level of the path run with target coordinates `τ̃`
  (the values the enumerator read with `%lf` from the decimal strings of the `.tg` file).

Each of these assumes only that the enumerator's computed values satisfy the rounding model (`PathOK`, `WtOK`, and the
model for reading the strings).
The GSO values `μ`, `r` are the strings of the files the enumerator reads (`numData.gsoT`, `gsoN`; cf.
`certificates/Wb2/inputs/gso-T116.txt`, `gso-cvp.txt`), converted to rationals by `parseGso`.
-/
import EEUL.SL29.NumSound
import EEUL.SL29.CommonEq
import EEULFastData.SL29NumData

namespace EEUL.SL29

open Finset Matrix EEUL.RowCheck EEULFast.SL29Num

theorem num_GT : numData.GT = B0.GTL := by decide +kernel
theorem num_GN : numData.GN = B0.GNL := by decide +kernel
theorem num_Up : numData.Up = B0.UpL := by decide +kernel

/-- A real vector on `Fin 56` as a function of `ℕ` indices (0 from 56 on). -/
def ext56 (x : Fin 56 → ℝ) : ℕ → ℝ := fun i => if h : i < 56 then x ⟨i, h⟩ else 0

lemma lsum_range {M : Type*} [AddCommMonoid M] (n : ℕ) (f : ℕ → M) :
    ((List.range n).map f).sum = ∑ i ∈ range n, f i := by
  induction n with
  | zero => simp
  | succ n ih => rw [sum_range_succ, ← ih]; simp [List.range_succ, List.sum_append]

lemma qf_congr (n : ℕ) (G : ℕ → ℕ → ℝ) {z z' : ℕ → ℝ} (h : ∀ i < n, z i = z' i) : qf n G z = qf n G z' := by
  unfold qf
  apply sum_congr rfl; intro i hi; apply sum_congr rfl; intro j hj
  rw [h i (mem_range.1 hi), h j (mem_range.1 hj)]

lemma Gr_eq (I : Inst) : Gr I = fun i j => (((I.G.getD i []).getD j 0 : ℤ) : ℝ) := by
  funext i j; simp [Gr, gq]

/-- The quadratic form with `ℕ` indices and the quadratic form on `Fin 56`. -/
lemma qf_eq (L : List (List ℤ)) (x : Fin 56 → ℝ) :
    qf nn (fun i j => (((L.getD i []).getD j 0 : ℤ) : ℝ)) (ext56 x) = x ⬝ᵥ ((ofRows 56 L).map (Int.cast : ℤ → ℝ) *ᵥ x) := by
  unfold qf
  simp only [dotProduct, mulVec, Matrix.map_apply, ofRows, of_apply]
  rw [show nn = 56 from rfl, sum_range]
  apply sum_congr rfl; intro i _
  rw [sum_range, mul_sum]
  apply sum_congr rfl; intro j _
  simp only [ext56, Fin.is_lt, dite_true, Fin.eta]
  ring

lemma qnorm_cast {n : ℕ} (G : Matrix (Fin n) (Fin n) ℤ) (y : Fin n → ℤ) :
    ((qnorm G y : ℤ) : ℝ) = (fun i => (y i : ℝ)) ⬝ᵥ (G.map (Int.cast : ℤ → ℝ) *ᵥ fun i => (y i : ℝ)) := by
  simp [qnorm, form, dotProduct, mulVec, Int.cast_sum, Int.cast_mul]

/-- Points of true norm `≤ 116` for the Gram matrix of `T116.in` (center 0). -/
theorem T_path (hchk : checkT numData = true) (y : Fin 56 → ℤ) (hy : qnorm B0.GTm y ≤ 116) (X : Run)
    (hX : PathOK nn (μr (instT numData)) (rr (instT numData)) (ext56 fun i => (y i : ℝ)) X)
    (hw0 : ∀ k, X.what k = 0) :
    ∀ k, k ≤ nn → X.ℓ k < 116 + 1 / 2 := by
  have h := inst_path (instT numData) hchk (fun _ => 0) (fun _ => 0) ?_ ?_ (ext56 fun i => (y i : ℝ)) ?_ X hX
    (wtBound_zero hw0)
  · intro k hk; have := h k hk; simpa [instT] using this
  · intro j _; simp [Tr, Tq, instT]
  · simp [nsq, instT]
  · simp only [add_zero]
    rw [Gr_eq, show (instT numData).G = B0.GTL from num_GT, qf_eq, ← qnorm_cast]
    have : ((qnorm B0.GTm y : ℤ) : ℝ) ≤ (116 : ℤ) := by exact_mod_cast hy
    simpa [instT] using this

/-- Points of true norm `≤ 232` for the Gram matrix of `Mprime.in` (basis of `M'`) (center 0). -/
theorem N_path (hchk : checkN numData = true) (y : Fin 56 → ℤ) (hy : qnorm B0.GNm y ≤ 232) (X : Run)
    (hX : PathOK nn (μr (instN numData)) (rr (instN numData)) (ext56 fun i => (y i : ℝ)) X)
    (hw0 : ∀ k, X.what k = 0) :
    ∀ k, k ≤ nn → X.ℓ k < 232 + 1 / 2 := by
  have h := inst_path (instN numData) hchk (fun _ => 0) (fun _ => 0) ?_ ?_ (ext56 fun i => (y i : ℝ)) ?_ X hX
    (wtBound_zero hw0)
  · intro k hk; have := h k hk; simpa [instN] using this
  · intro j _; simp [Tr, Tq, instN]
  · simp [nsq, instN]
  · simp only [add_zero]
    rw [Gr_eq, show (instN numData).G = B0.GNL from num_GN, qf_eq, ← qnorm_cast]
    have : ((qnorm B0.GNm y : ℤ) : ℝ) ≤ (232 : ℤ) := by exact_mod_cast hy
    simpa [instN] using this

/-! ## Closest-vector targets -/

lemma toV_vecMatI (v : List ℤ) (M : List (List ℤ)) : toV 56 (vecMatI nn v M) = toV 56 v ᵥ* ofRows 56 M := by
  ext j
  simp only [toV, vecMatI, vecMul, dotProduct, ofRows, of_apply]
  rw [List.getD_eq_getElem?_getD, List.getElem?_map, List.getElem?_range (show j.1 < nn from j.2)]
  simp only [Option.map_some, Option.getD_some]
  rw [lsum_range, show nn = 56 from rfl]
  try rw [sum_range]

/-- `b · Up · NN = 29 I` (`Mp = Up · NN`, `b Mpᵀ = 29 I`, `Mp` is symmetric). -/
lemma bUpNN : B0.Bm * ofRows 56 B0.UpL * B0.NNm = (29 : ℤ) • (1 : Matrix (Fin 56) (Fin 56) ℤ) := by
  have h1 : ofRows 56 B0.UpL * B0.NNm = ofRows 56 B0.MpL := by
    rw [← B0.mulUpNN, B0.transNN, transpose_transpose]
  rw [Matrix.mul_assoc, h1, B0.symMp, B0.mulBMp, B0.m29_eq]

lemma GN_conj : B0.NNm * B0.Bm * B0.NNmᵀ = B0.GNm := by
  have h1 : B0.NNm * B0.Bm = ofRows 56 B0.NNb := by rw [← B0.mulNNB, B0.bm_symm]
  rw [h1, B0.mulNNBNN]

/-- The true target `τ = t b Up / 29` (`τ NN = t`). -/
noncomputable def tauR (t : List ℤ) (i : ℕ) : ℝ := (((vecMatI nn (vecMatI nn t B0.bL) B0.UpL).getD i 0 : ℤ) : ℝ) / 29

/-- **The norm on the target coset in `B₀`, and the quadratic form in the enumerator's coordinates.** -/
lemma tau_link (t : List ℤ) (y : Fin 56 → ℤ) :
    ((qnorm B0.Bm (toV 56 t + y ᵥ* B0.NNm) : ℤ) : ℝ)
      = qf nn (fun i j => (((B0.GNL.getD i []).getD j 0 : ℤ) : ℝ))
          (fun i => ext56 (fun i => (y i : ℝ)) i + tauR t i) := by
  have emap : ∀ M N : Matrix (Fin 56) (Fin 56) ℤ,
      (M * N).map (Int.cast : ℤ → ℝ) = M.map Int.cast * N.map Int.cast :=
    fun M N => Matrix.map_mul (f := Int.castRingHom ℝ)
  set t29 : Fin 56 → ℤ := toV 56 (vecMatI nn (vecMatI nn t B0.bL) B0.UpL)
  have ht29 : t29 = toV 56 t ᵥ* B0.Bm ᵥ* ofRows 56 B0.UpL := by
    simp only [t29, toV_vecMatI]
  have hint : t29 ᵥ* B0.NNm = (29 : ℤ) • toV 56 t := by
    rw [ht29, vecMul_vecMul, vecMul_vecMul, ← Matrix.mul_assoc, bUpNN, vecMul_smul, vecMul_one]
  set z : Fin 56 → ℝ := fun i => (y i : ℝ) + (t29 i : ℝ) / 29
  have hx : (fun j => (((toV 56 t + y ᵥ* B0.NNm) j : ℤ) : ℝ)) = z ᵥ* B0.NNm.map (Int.cast : ℤ → ℝ) := by
    funext j
    have hj := congrFun hint j
    simp only [vecMul, dotProduct, Pi.smul_apply, smul_eq_mul] at hj
    have hj' : ∑ i, (t29 i : ℝ) * (B0.NNm i j : ℝ) = 29 * (toV 56 t j : ℝ) := by exact_mod_cast hj
    have e : ∑ i, z i * (B0.NNm i j : ℝ)
        = ∑ i, (y i : ℝ) * (B0.NNm i j : ℝ) + (∑ i, (t29 i : ℝ) * (B0.NNm i j : ℝ)) / 29 := by
      rw [sum_div, ← sum_add_distrib]; apply sum_congr rfl; intro i _; simp only [z]; ring
    simp only [vecMul, dotProduct, Matrix.map_apply, Pi.add_apply]
    rw [e, hj']
    push_cast; ring
  rw [qnorm_cast, hx]
  have hq : (z ᵥ* B0.NNm.map (Int.cast : ℤ → ℝ)) ⬝ᵥ (B0.Bm.map Int.cast *ᵥ (z ᵥ* B0.NNm.map Int.cast))
      = z ⬝ᵥ ((B0.NNm.map (Int.cast : ℤ → ℝ) * B0.Bm.map Int.cast * (B0.NNm.map Int.cast)ᵀ) *ᵥ z) := by
    rw [← mulVec_mulVec, ← mulVec_mulVec, dotProduct_mulVec, mulVec_transpose, dotProduct_mulVec,
      vecMul_vecMul]
    simp only [dotProduct_mulVec, vecMul_vecMul]
  have hG : B0.NNm.map (Int.cast : ℤ → ℝ) * B0.Bm.map Int.cast * (B0.NNm.map Int.cast)ᵀ
      = B0.GNm.map Int.cast := by
    rw [← GN_conj, emap, emap, transpose_map]
  rw [hq, hG]
  rw [qf_congr nn _ (z' := ext56 z)]
  · rw [qf_eq]
  · intro i hi
    simp only [ext56, show i < 56 from hi, dite_true, z, tauR, t29, toV]

/-- The target string converted to rationals (coordinate `j`). -/
noncomputable def sDec (s : String) (j : ℕ) : ℝ := (vq (parseAll parseDecC (tokens s)) j : ℝ)

/-- **Closest-vector target `i` of a lattice.** `τ̃` is the value the enumerator read from the string
(`|τ̃_j − s_j| ≤ u|s_j| + η`). -/
theorem C_path (hG : checkGroups numData = true) (D : EEULFast.SL29.LatData) (taus : List String)
    (hτ : tauOK numData EEULFast.SL29.common.b D.targets taus = true)
    (i : ℕ) (hi : i < D.targets.length) (y : Fin 56 → ℤ)
    (hy : qnorm B0.Bm (toV 56 (D.targets.getD i (0, [])).2 + y ᵥ* B0.NNm) ≤ (D.targets.getD i (0, [])).1)
    (τt : ℕ → ℝ) (hτt : ∀ j, j < nn → |τt j - sDec (taus.getD i "") j| ≤ uR * |sDec (taus.getD i "") j| + ηR)
    (X : Run) (hX : PathOK nn (μr (instN numData)) (rr (instN numData)) (ext56 fun i => (y i : ℝ)) X)
    (W : WtRun) (hW : WtOK nn (μr (instN numData)) τt X W) :
    ∀ k, k ≤ nn → X.ℓ k < ((D.targets.getD i (0, [])).1 : ℝ) + 1 / 2 := by
  simp only [tauOK, Bool.and_eq_true, beq_iff_eq, allR_iff] at hτ
  have h1 := hτ.2 i hi
  set rad := (D.targets.getD i (0, [])).1
  set tv := (D.targets.getD i (0, [])).2
  set s := taus.getD i ""
  unfold tauOne at h1
  rw [common_b, num_Up] at h1
  split at h1
  · exact absurd h1 (by simp)
  rename_i g hg
  have hgR : g.1 = rad := by have := List.find?_some hg; simpa using this
  have hgm : g ∈ numData.groups := List.mem_of_find?_eq_some hg
  have hI : instCheck (instC numData g) = true := by
    simp only [checkGroups, List.all_eq_true] at hG; exact hG g hgm
  simp only [Bool.and_eq_true, beq_iff_eq, decide_eq_true_eq, allR_iff, and_assoc] at h1
  obtain ⟨hsl, htl, hT, hδ⟩ := h1
  set sv := parseAll parseDecC (tokens s)
  -- bounds on the target
  have hTj : ∀ j ∈ range nn, |τt j| ≤ Tr (instC numData g) j := by
    intro j hj
    have a := (Rat.cast_le (K := ℝ)).2 (hT j (mem_range.1 hj))
    simp only [Rat.cast_add, Rat.cast_mul, Rat.cast_one, cast_qabs] at a
    have b : |τt j - (vq sv j : ℝ)| ≤ (u : ℝ) * |(vq sv j : ℝ)| + (eta : ℝ) := hτt j (mem_range.1 hj)
    have c := abs_sub_abs_le_abs_sub (τt j) (vq sv j : ℝ)
    show |τt j| ≤ ((vq g.2.1 j : ℚ) : ℝ)
    linarith
  have hδτ : nsq nn (fun j => τt j - tauR tv j) ≤ ((instC numData g).delta : ℝ) ^ 2 := by
    have a := (Rat.cast_le (K := ℝ)).2 hδ
    simp only [cast_sumR, Rat.cast_pow, Rat.cast_add, Rat.cast_mul, cast_qabs, Rat.cast_sub, Rat.cast_div,
      Rat.cast_intCast, Rat.cast_ofNat] at a
    refine le_trans ?_ (le_of_le_of_eq a (by simp [instC]))
    unfold nsq; apply sum_le_sum; intro j hj
    have b : |τt j - (vq sv j : ℝ)| ≤ (u : ℝ) * |(vq sv j : ℝ)| + (eta : ℝ) := hτt j (mem_range.1 hj)
    have e : |τt j - tauR tv j| ≤ |(vq sv j : ℝ) - tauR tv j| + ((u : ℝ) * |(vq sv j : ℝ)| + (eta : ℝ)) := by
      have := abs_add_le (τt j - (vq sv j : ℝ)) ((vq sv j : ℝ) - tauR tv j)
      simp only [sub_add_sub_cancel] at this; linarith
    have := pow_le_pow_left₀ (abs_nonneg _) e 2
    rw [sq_abs] at this
    exact this.trans (le_of_eq (by simp only [tauR]; ring))
  have hyR : qf nn (Gr (instC numData g)) (fun j => ext56 (fun i => (y i : ℝ)) j + tauR tv j)
      ≤ ((instC numData g).R : ℝ) := by
    rw [Gr_eq, show (instC numData g).G = B0.GNL from num_GN, ← tau_link]
    have : ((qnorm B0.Bm (toV 56 tv + y ᵥ* B0.NNm) : ℤ) : ℝ) ≤ (rad : ℝ) := by exact_mod_cast hy
    simpa [instC, hgR] using this
  have h := inst_path (instC numData g) hI (tauR tv) τt hTj hδτ (ext56 fun i => (y i : ℝ)) hyR X hX
    (wtBound_of_ok hW)
  intro k hk
  have := h k hk
  simpa [instC, hgR] using this

end EEUL.SL29
