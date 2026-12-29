/-
# Input facts of the B0 stage of W_b²

`B₀ = ℤ⁵⁶` (row vectors), `b` = `ofRows 56 bL`, `q(x) = qnorm b x`. The class is
`cls x = x P₀ mod 29 ∈ (ZMod 29)⁸`.
The matrix identities and congruences of the data (`B0Data.lean`) are checked in
`B0Checks/Combine.lean` (kernel `decide`, nothing native). This file restates them in the form of
the hypotheses of the reduction (Lemma 5.7 of `proof/ch5-wb2.typ`).

- `qb_even`: `q(x)` is even (`b` is symmetric with even diagonal).
- `qb_act₁/₂`: the generators preserve `q` (`g b gᵀ = b`).
- `cls_act₁/₂`: `cls(x g) = cls(x) A_g` (`g P₀ ≡ P₀ A_g (mod 29)`).
- `ker_cls`: if `cls x = 0` then `x = y · NN` (`b ≡ P₀ C (mod 29)`, `b · Mp = 29 I`, `Mp = Up · NN`).
- `qb_NN`: `q(y · NN) = qnorm GN y` (`GN` is the Gram matrix of the enumerator input
  `certificates/Wb2/inputs/Mprime.in`).
- `hM_of_N`: from the fact about the enumerator input "`GN` has no nonzero element of norm `≤ 232`",
  the hypothesis `hM` of the reduction.
- `T_link`: every `x` can be written `x = y · Um`, with `q(x) = qnorm GT y` and
  `cls x = y · Pr mod 29` (the Gram matrix and class matrix of `certificates/Wb2/inputs/T116.in`).
-/
import EEUL.SL29.B0Checks.Combine
import EEUL.Lattice.Basic
import Mathlib.Data.ZMod.Basic

namespace EEUL.SL29.B0

open EEUL EEUL.RowCheck EEUL.SL29 Matrix

abbrev Bm : Gram 56 := ofRows 56 bL
abbrev G1 : Gram 56 := ofRows 56 g1L
abbrev G2 : Gram 56 := ofRows 56 g2L
abbrev NNm : Gram 56 := ofRows 56 NNL
abbrev GNm : Gram 56 := ofRows 56 GNL
abbrev Umm : Gram 56 := ofRows 56 UmL
abbrev GTm : Gram 56 := ofRows 56 GTL
abbrev P0m : Matrix (Fin 56) (Fin 8) ℤ := ofRowsR 56 8 P0L
abbrev A1m : Matrix (Fin 8) (Fin 8) ℤ := (ofRowsR 8 8 A1T)ᵀ
abbrev A2m : Matrix (Fin 8) (Fin 8) ℤ := (ofRowsR 8 8 A2T)ᵀ
abbrev Cm : Matrix (Fin 8) (Fin 56) ℤ := (ofRowsR 56 8 CT)ᵀ
abbrev Prm : Matrix (Fin 56) (Fin 8) ℤ := ofRowsR 56 8 PrL

/-- `ℤ → ZMod 29`. -/
abbrev cz : ℤ →+* ZMod 29 := Int.castRingHom (ZMod 29)

/-- The class: `x P₀ mod 29`. -/
def cls (x : Fin 56 → ℤ) : Fin 8 → ZMod 29 := fun j => cz ((x ᵥ* P0m) j)

lemma ofRowsR_sq (n : ℕ) (A : List (List ℤ)) : ofRowsR n n A = ofRows n A := rfl

/-- In general: `q_{A G Aᵀ}(x) = q_G(x A)`. -/
lemma qnorm_conj {n : ℕ} (A G : Gram n) (x : Fin n → ℤ) : qnorm (A * G * Aᵀ) x = qnorm G (x ᵥ* A) := by
  unfold qnorm form
  rw [← mulVec_mulVec, ← mulVec_mulVec, dotProduct_mulVec, mulVec_transpose]

lemma cast_vecMul {m n : ℕ} (x : Fin m → ℤ) (M : Matrix (Fin m) (Fin n) ℤ) :
    (fun j => cz ((x ᵥ* M) j)) = (cz ∘ x) ᵥ* M.map cz := funext (RingHom.map_vecMul cz M x)

lemma cast_congr {m n : ℕ} (M N : Matrix (Fin m) (Fin n) ℤ) (h : ∀ i j, M i j ≡ N i j [ZMOD 29]) :
    M.map cz = N.map cz := by
  ext i j; simp only [map_apply, cz, eq_intCast]; exact (ZMod.intCast_eq_intCast_iff _ _ _).2 (h i j)

lemma bm_symm : Bmᵀ = Bm := symB.symm

theorem qb_even (x : Fin 56 → ℤ) : Even (qnorm Bm x) := by
  have hs : ∀ i j, Bm i j = Bm j i := fun i j => by
    have := congrFun (congrFun symB i) j; simpa [transpose_apply] using this
  exact (isEven_iff_diag hs).2 (fun i => diag_even diagB i) x

lemma conj_g1 : G1 * Bm * G1ᵀ = Bm := by
  have h1 : G1 * Bm = ofRows 56 g1b := by rw [← mulG1B, bm_symm]
  rw [h1, mulG1BG]

lemma conj_g2 : G2 * Bm * G2ᵀ = Bm := by
  have h1 : G2 * Bm = ofRows 56 g2b := by rw [← mulG2B, bm_symm]
  rw [h1, mulG2BG]

theorem qb_act₁ (x : Fin 56 → ℤ) : qnorm Bm (x ᵥ* G1) = qnorm Bm x := by
  rw [← qnorm_conj, conj_g1]

theorem qb_act₂ (x : Fin 56 → ℤ) : qnorm Bm (x ᵥ* G2) = qnorm Bm x := by
  rw [← qnorm_conj, conj_g2]

lemma P0m_eq : P0m = (ofRowsR 8 56 P0T)ᵀ := transR_spec trP0

theorem cls_act₁ (x : Fin 56 → ℤ) : cls (x ᵥ* G1) = cls x ᵥ* A1m.map cz := by
  have hc : (G1 * P0m).map cz = (P0m * A1m).map cz := by
    apply cast_congr; intro i j
    have := modG1P i j
    rw [ofRowsR_sq] at this
    have e : G1 * P0m = ofRows 56 g1L * (ofRowsR 8 56 P0T)ᵀ := by rw [P0m_eq]
    rw [e]; exact this
  unfold cls
  rw [vecMul_vecMul, cast_vecMul, hc, Matrix.map_mul, ← vecMul_vecMul, ← cast_vecMul]

theorem cls_act₂ (x : Fin 56 → ℤ) : cls (x ᵥ* G2) = cls x ᵥ* A2m.map cz := by
  have hc : (G2 * P0m).map cz = (P0m * A2m).map cz := by
    apply cast_congr; intro i j
    have := modG2P i j
    rw [ofRowsR_sq] at this
    have e : G2 * P0m = ofRows 56 g2L * (ofRowsR 8 56 P0T)ᵀ := by rw [P0m_eq]
    rw [e]; exact this
  unfold cls
  rw [vecMul_vecMul, cast_vecMul, hc, Matrix.map_mul, ← vecMul_vecMul, ← cast_vecMul]

/-- If the class is 0, the element lies in `M'` (an integer combination of the rows of `NN`). -/
theorem ker_cls (x : Fin 56 → ℤ) (hx : cls x = 0) : ∃ y : Fin 56 → ℤ, x = y ᵥ* NNm := by
  -- x b ≡ 0 (mod 29)
  have hb : Bm.map cz = (P0m * Cm).map cz := by
    apply cast_congr; intro i j
    have := modPC i j
    exact this.symm
  have h0 : (fun j => cz ((x ᵥ* Bm) j)) = 0 := by
    rw [cast_vecMul, hb, Matrix.map_mul, ← vecMul_vecMul, ← cast_vecMul]
    have : (fun j => cz ((x ᵥ* P0m) j)) = 0 := hx
    rw [this, zero_vecMul]
  have hdvd : ∀ j, (29 : ℤ) ∣ (x ᵥ* Bm) j := by
    intro j
    have := congrFun h0 j
    simp only [cz, eq_intCast, Pi.zero_apply] at this
    exact_mod_cast (ZMod.intCast_zmod_eq_zero_iff_dvd _ 29).1 this
  set z : Fin 56 → ℤ := fun j => (x ᵥ* Bm) j / 29 with hz
  have hxb : x ᵥ* Bm = (29 : ℤ) • z := by
    ext j; simp only [hz, Pi.smul_apply, smul_eq_mul]; exact (Int.mul_ediv_cancel' (hdvd j)).symm
  have hMp : Bm * (ofRows 56 MpL)ᵀ = (29 : ℤ) • 1 := by rw [mulBMp, m29_eq]
  have h29 : (29 : ℤ) • x = (29 : ℤ) • (z ᵥ* (ofRows 56 MpL)ᵀ) := by
    calc (29 : ℤ) • x = x ᵥ* ((29 : ℤ) • 1) := by rw [vecMul_smul, vecMul_one]
      _ = x ᵥ* Bm ᵥ* (ofRows 56 MpL)ᵀ := by rw [vecMul_vecMul, hMp]
      _ = (29 : ℤ) • (z ᵥ* (ofRows 56 MpL)ᵀ) := by rw [hxb, smul_vecMul]
  have hx' : x = z ᵥ* (ofRows 56 MpL)ᵀ := smul_right_injective _ (by norm_num : (29 : ℤ) ≠ 0) h29
  have hMpS : (ofRows 56 MpL)ᵀ = (ofRows 56 MpL) := symMp.symm
  have hMpN : (ofRows 56 MpL) = ofRows 56 UpL * NNm := by
    rw [← mulUpNN, transNN, transpose_transpose]
  refine ⟨z ᵥ* ofRows 56 UpL, ?_⟩
  rw [hx', hMpS, hMpN, vecMul_vecMul]

theorem qb_NN (y : Fin 56 → ℤ) : qnorm Bm (y ᵥ* NNm) = qnorm GNm y := by
  have h1 : NNm * Bm = ofRows 56 NNb := by rw [← mulNNB, bm_symm]
  have h2 : NNm * Bm * NNmᵀ = GNm := by rw [h1, mulNNBNN]
  rw [← qnorm_conj, h2]

/-- **The hypothesis `hM` of the reduction**: if the enumerator input `GN` has no nonzero element of
norm `≤ 232`, then nonzero elements of `M'` have `q > 232`. -/
theorem hM_of_N (hN : ∀ y : Fin 56 → ℤ, y ≠ 0 → 232 < qnorm GNm y) (x : Fin 56 → ℤ) (hx : cls x = 0)
    (hx0 : x ≠ 0) : 232 < qnorm Bm x := by
  obtain ⟨y, rfl⟩ := ker_cls x hx
  have hy : y ≠ 0 := by rintro rfl; exact hx0 (zero_vecMul _)
  rw [qb_NN]; exact hN y hy

/-- **Link with the input of T**: every `x` can be written `x = y Um`, and its norm and class are
computed by the Gram matrix and class matrix of `T116.in`. -/
theorem T_link (x : Fin 56 → ℤ) : ∃ y : Fin 56 → ℤ, x = y ᵥ* Umm ∧ qnorm Bm x = qnorm GTm y ∧
    cls x = fun j => cz ((y ᵥ* Prm) j) := by
  set Vm : Gram 56 := (ofRows 56 VmT)ᵀ
  have hUV : Umm * Vm = 1 := by
    have := mulUmVm; rw [id_eq, one_smul] at this; exact this
  have hVU : Vm * Umm = 1 := mul_eq_one_comm.1 hUV
  refine ⟨x ᵥ* Vm, ?_, ?_, ?_⟩
  · rw [vecMul_vecMul, hVU, vecMul_one]
  · have h1 : Umm * Bm = ofRows 56 Umb := by rw [← mulUmB, bm_symm]
    have h2 : Umm * Bm * Ummᵀ = GTm := by rw [h1, mulUmBUm]
    conv_lhs => rw [show x = (x ᵥ* Vm) ᵥ* Umm by rw [vecMul_vecMul, hVU, vecMul_one]]
    rw [← qnorm_conj, h2]
  · have hc : (Umm * P0m).map cz = Prm.map cz := by
      apply cast_congr; intro i j
      have := modUmP i j
      rw [ofRowsR_sq] at this
      have e : Umm * P0m = ofRows 56 UmL * (ofRowsR 8 56 P0T)ᵀ := by rw [P0m_eq]
      rw [e]; exact this
    unfold cls
    conv_lhs => rw [show x = (x ᵥ* Vm) ᵥ* Umm by rw [vecMul_vecMul, hVU, vecMul_one]]
    rw [vecMul_vecMul, cast_vecMul, hc, ← cast_vecMul]

end EEUL.SL29.B0
