/-
# Correctness of the checkers of `ModCheckCore` (with Mathlib)

Rectangular matrices `ofRowsR m n A : Matrix (Fin m) (Fin n) ℤ` and congruences mod `p` (`Int.ModEq`).
-/
import EEUL.Lattice.RowCheck
import EEUL.SL29.ModCheckCore

namespace EEUL.SL29

open EEUL.RowCheck Matrix

/-- View a list of lists as an `m × n` integer matrix (missing entries are 0). -/
def ofRowsR (m n : ℕ) (A : List (List ℤ)) : Matrix (Fin m) (Fin n) ℤ :=
  Matrix.of fun i j => (A.getD i []).getD j 0

lemma rowR_length {m n : ℕ} {A : List (List ℤ)} (h : shapeR m n A = true) {i : ℕ} (hi : i < m) :
    (A.getD i []).length = n := by
  simp only [shapeR, Bool.and_eq_true, beq_iff_eq, List.all_eq_true] at h
  obtain ⟨hl, hr⟩ := h
  have hi' : i < A.length := hl ▸ hi
  rw [List.getD_eq_getElem _ _ hi']
  simpa using hr _ (List.getElem_mem hi')

lemma mulR_apply {m k n : ℕ} {A Bt : List (List ℤ)} (hA : shapeR m k A = true) (hB : shapeR n k Bt = true)
    (i : Fin m) (j : Fin n) :
    (ofRowsR m k A * (ofRowsR n k Bt)ᵀ) i j = dotL (A.getD i []) (Bt.getD j []) := by
  simp only [mul_apply, transpose_apply, ofRowsR, of_apply]
  rw [dotL_eq k _ _ (rowR_length hA i.2) (rowR_length hB j.2)]

/-- **Correctness of the product check mod p**: `A Btᵀ ≡ P (mod p)` (entrywise). -/
theorem modRow_spec {p : ℤ} {m k n : ℕ} {A Bt P : List (List ℤ)} (hA : shapeR m k A = true)
    (hB : shapeR n k Bt = true) (h : ∀ i : Fin m, modRow p n A Bt P i = true) (i : Fin m) (j : Fin n) :
    (ofRowsR m k A * (ofRowsR n k Bt)ᵀ) i j ≡ ofRowsR m n P i j [ZMOD p] := by
  rw [mulR_apply hA hB]
  have := h i
  simp only [modRow, List.all_eq_true, List.mem_range, beq_iff_eq] at this
  have h2 := this j j.2
  simp only [ofRowsR, of_apply]
  rw [Int.modEq_iff_dvd, ← dvd_neg, neg_sub]
  exact Int.dvd_of_emod_eq_zero h2

/-- **Correctness of the check of two products mod p**: `A Btᵀ ≡ C Dtᵀ (mod p)`. -/
theorem modRow2_spec {p : ℤ} {m k k' n : ℕ} {A Bt C Dt : List (List ℤ)} (hA : shapeR m k A = true)
    (hB : shapeR n k Bt = true) (hC : shapeR m k' C = true) (hD : shapeR n k' Dt = true)
    (h : ∀ i : Fin m, modRow2 p n A Bt C Dt i = true) (i : Fin m) (j : Fin n) :
    (ofRowsR m k A * (ofRowsR n k Bt)ᵀ) i j ≡ (ofRowsR m k' C * (ofRowsR n k' Dt)ᵀ) i j [ZMOD p] := by
  rw [mulR_apply hA hB, mulR_apply hC hD]
  have := h i
  simp only [modRow2, List.all_eq_true, List.mem_range, beq_iff_eq] at this
  have h2 := this j j.2
  rw [Int.modEq_iff_dvd, ← dvd_neg, neg_sub]
  exact Int.dvd_of_emod_eq_zero h2

/-- Correctness of the rectangular transpose check. -/
theorem transR_spec {m n : ℕ} {A B : List (List ℤ)} (h : transR m n A B = true) :
    ofRowsR m n A = (ofRowsR n m B)ᵀ := by
  ext i j
  simp only [transR, List.all_eq_true, List.mem_range, beq_iff_eq] at h
  simp only [ofRowsR, transpose_apply, of_apply]
  exact h i i.2 j j.2

end EEUL.SL29
