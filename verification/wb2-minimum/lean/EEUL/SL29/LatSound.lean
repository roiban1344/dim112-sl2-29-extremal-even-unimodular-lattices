/-
# What holds when the per-lattice checker returns `true` (ordinary proofs, checked by the kernel)

From `EEULFast.SL29.checkMat C D = true`, extract the matrix identities and congruences (C1–C4)
in the language of `Matrix`.
-/
import EEUL.SL29.ListMat

namespace EEUL.SL29

open EEUL.RowCheck Matrix EEULFast.SL29

/-- The content of C1–C4 (in the language of `Matrix`). -/
structure MatFacts (C : Common) (D : LatData) : Prop where
  shX1 : shp 112 56 D.X1 = true
  shX2 : shp 112 56 D.X2 = true
  shGram : shp 112 112 D.Gram = true
  shb : shp 56 56 C.b = true
  shg1 : shp 56 56 C.g1 = true
  shg2 : shp 56 56 C.g2 = true
  shP0 : shp 56 8 C.P0 = true
  shA1 : shp 8 8 C.A1 = true
  shA2 : shp 8 8 C.A2 = true
  shPhi : shp 8 8 D.Phi = true
  shPsi : shp 8 8 D.Psi = true
  b_symm : (ofRowsR 56 56 C.b)ᵀ = ofRowsR 56 56 C.b
  norm : ofRowsR 112 56 D.X1 * ofRowsR 56 56 C.b * (ofRowsR 112 56 D.X1)ᵀ
      + ofRowsR 112 56 D.X2 * ofRowsR 56 56 C.b * (ofRowsR 112 56 D.X2)ᵀ = (29 : ℤ) • ofRowsR 112 112 D.Gram
  gram_symm : (ofRowsR 112 112 D.Gram)ᵀ = ofRowsR 112 112 D.Gram
  gram_diag : ∀ i : Fin 112, ofRowsR 112 112 D.Gram i i % 2 = 0
  gram_inv : ofRowsR 112 112 D.Gram * ofRowsR 112 112 D.H = 1
  inv1₁ : ofRowsR 112 56 D.X1 * ofRowsR 56 56 C.g1 = ofRowsR 112 112 D.K1 * ofRowsR 112 56 D.X1
  inv1₂ : ofRowsR 112 56 D.X2 * ofRowsR 56 56 C.g1 = ofRowsR 112 112 D.K1 * ofRowsR 112 56 D.X2
  inv2₁ : ofRowsR 112 56 D.X1 * ofRowsR 56 56 C.g2 = ofRowsR 112 112 D.K2 * ofRowsR 112 56 D.X1
  inv2₂ : ofRowsR 112 56 D.X2 * ofRowsR 56 56 C.g2 = ofRowsR 112 112 D.K2 * ofRowsR 112 56 D.X2
  graph : ∀ i j, (ofRowsR 112 56 D.X2 * ofRowsR 56 8 C.P0) i j
      ≡ (ofRowsR 112 56 D.X1 * ofRowsR 56 8 C.P0 * ofRowsR 8 8 D.Phi) i j [ZMOD 29]
  phipsi : ∀ i j, (ofRowsR 8 8 D.Phi * ofRowsR 8 8 D.Psi) i j ≡ (1 : Matrix (Fin 8) (Fin 8) ℤ) i j [ZMOD 29]
  psiphi : ∀ i j, (ofRowsR 8 8 D.Psi * ofRowsR 8 8 D.Phi) i j ≡ (1 : Matrix (Fin 8) (Fin 8) ℤ) i j [ZMOD 29]
  wit_norm : toV 112 D.wit ⬝ᵥ (toV 112 D.wit ᵥ* ofRowsR 112 112 D.Gram) = 10

theorem matFacts_of_check {C : Common} {D : LatData} (h : checkMat C D = true) : MatFacts C D := by
  simp only [checkMat, Bool.and_eq_true, beq_iff_eq, and_assoc] at h
  obtain ⟨hb, hg1, hg2, hP0, hA1, hA2, hX1, hX2, hG, hH, hK1, hK2, hPhi, hPsi, hbs, hnorm, hGs, hGd, hGH,
    h11, h12, h21, h22, hgr, hpp, hqq, hwl, hwn⟩ := h
  have tr : ∀ {m n : ℕ} {A : List (List ℤ)}, shp m n A = true → ofRowsR n m (trL n A) = (ofRowsR m n A)ᵀ :=
    fun h => ofRowsR_trL h
  have mt : ∀ {m n k : ℕ} {A Bt : List (List ℤ)}, shp m k A = true → shp n k Bt = true →
      ofRowsR m n (mulT A Bt) = ofRowsR m k A * (ofRowsR n k Bt)ᵀ := fun hA hB => ofRowsR_mulT hA hB
  have bS : (ofRowsR 56 56 C.b)ᵀ = ofRowsR 56 56 C.b := by rw [← tr hb, hbs]
  -- X b (b is symmetric, so mulT X b = X bᵀ = X b)
  have Xb1 : ofRowsR 112 56 (mulT D.X1 C.b) = ofRowsR 112 56 D.X1 * ofRowsR 56 56 C.b := by rw [mt hX1 hb, bS]
  have Xb2 : ofRowsR 112 56 (mulT D.X2 C.b) = ofRowsR 112 56 D.X2 * ofRowsR 56 56 C.b := by rw [mt hX2 hb, bS]
  have sXb1 := shp_mulT (n := 56) hX1 hb
  have sXb2 := shp_mulT (n := 56) hX2 hb
  refine ⟨hX1, hX2, hG, hb, hg1, hg2, hP0, hA1, hA2, hPhi, hPsi, bS, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · have := congrArg (ofRowsR 112 112) hnorm
    rw [ofRowsR_addL (shp_mulT sXb1 hX1) (shp_mulT sXb2 hX2), mt sXb1 hX1, mt sXb2 hX2, Xb1, Xb2,
      ofRowsR_scaleL 29 hG] at this
    exact this
  · rw [← tr hG, hGs]
  · intro i
    simp only [List.all_eq_true, List.mem_range, beq_iff_eq] at hGd
    exact hGd i i.2
  · have := congrArg (ofRowsR 112 112) hGH
    rw [mt hG (shp_trL (m := 112) (shp_iff ▸ (show shp 112 112 D.H = true from hH))), tr hH,
      transpose_transpose, ofRowsR_idL] at this
    exact this
  · have := congrArg (ofRowsR 112 56) h11
    rw [mt hX1 (shp_trL hg1), tr hg1, transpose_transpose, mt hK1 (shp_trL hX1), tr hX1, transpose_transpose] at this
    exact this
  · have := congrArg (ofRowsR 112 56) h12
    rw [mt hX2 (shp_trL hg1), tr hg1, transpose_transpose, mt hK1 (shp_trL hX2), tr hX2, transpose_transpose] at this
    exact this
  · have := congrArg (ofRowsR 112 56) h21
    rw [mt hX1 (shp_trL hg2), tr hg2, transpose_transpose, mt hK2 (shp_trL hX1), tr hX1, transpose_transpose] at this
    exact this
  · have := congrArg (ofRowsR 112 56) h22
    rw [mt hX2 (shp_trL hg2), tr hg2, transpose_transpose, mt hK2 (shp_trL hX2), tr hX2, transpose_transpose] at this
    exact this
  · intro i j
    have := modEq_of_modM (shp_mulT hX2 (shp_trL hP0)) (shp_mulT (shp_mulT hX1 (shp_trL hP0)) (shp_trL hPhi)) hgr i j
    rw [mt hX2 (shp_trL hP0), tr hP0, transpose_transpose, mt (shp_mulT hX1 (shp_trL hP0)) (shp_trL hPhi),
      tr hPhi, transpose_transpose, mt hX1 (shp_trL hP0), tr hP0, transpose_transpose] at this
    exact this
  · intro i j
    have := modEq_one_of_modM (shp_mulT hPhi (shp_trL hPsi)) hpp i j
    rw [mt hPhi (shp_trL hPsi), tr hPsi, transpose_transpose] at this
    exact this
  · intro i j
    have := modEq_one_of_modM (shp_mulT hPsi (shp_trL hPhi)) hqq i j
    rw [mt hPsi (shp_trL hPhi), tr hPhi, transpose_transpose] at this
    exact this

  · rw [fdot_eq, dotL_eq 112 _ _ hwl (vecMat_length _ _)] at hwn
    rw [← toV_vecMat hwl hG]; exact hwn

end EEUL.SL29
