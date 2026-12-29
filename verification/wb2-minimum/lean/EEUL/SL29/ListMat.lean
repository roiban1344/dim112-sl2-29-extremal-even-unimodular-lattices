/-
# Meaning of the list operations of the machine-code checker (`EEULFast/SL29Check.lean`)
(ordinary proofs, checked by the kernel)

Translates `mulT`, `trL`, `vecMat`, `addL`, `scaleL`, `idL`, `modV`, `modM`, `shp` into the language
of `ofRowsR` (rectangular matrices) and `toV` (vectors). The statements hold under shape
(number of rows and columns) hypotheses.
-/
import EEUL.SL29.ModCheck
import EEULFast.SL29Check

namespace EEUL.SL29

open EEUL.RowCheck Matrix

/-- View a list as a vector of length `n` (missing entries are 0). -/
def toV (n : ℕ) (l : List ℤ) : Fin n → ℤ := fun i => l.getD i 0

lemma fdot_eq (a b : List ℤ) : EEULFast.SL29.dot a b = dotL a b := by
  induction a generalizing b with
  | nil => cases b <;> rfl
  | cons x as ih => cases b with
    | nil => rfl
    | cons y bs => simp only [EEULFast.SL29.dot, dotL, ih]

lemma shp_iff {m n : ℕ} {A : List (List ℤ)} : EEULFast.SL29.shp m n A = shapeR m n A := rfl

lemma shp_len {m n : ℕ} {A : List (List ℤ)} (h : EEULFast.SL29.shp m n A = true) : A.length = m := by
  simp only [EEULFast.SL29.shp, Bool.and_eq_true, beq_iff_eq] at h; exact h.1

lemma shp_row {m n : ℕ} {A : List (List ℤ)} (h : EEULFast.SL29.shp m n A = true) {i : ℕ} (hi : i < m) :
    (A.getD i []).length = n := rowR_length (m := m) h hi

lemma getD_map_lt {α β : Type} (l : List α) (f : α → β) (d : β) (d' : α) {i : ℕ} (hi : i < l.length) :
    (l.map f).getD i d = f (l.getD i d') := by
  rw [List.getD_eq_getElem _ _ (by simpa using hi), List.getD_eq_getElem _ _ hi]; simp

/-- Shape of a product. -/
lemma shp_mulT {m n k : ℕ} {A Bt : List (List ℤ)} (hA : EEULFast.SL29.shp m k A = true)
    (hB : EEULFast.SL29.shp n k Bt = true) : EEULFast.SL29.shp m n (EEULFast.SL29.mulT A Bt) = true := by
  simp only [EEULFast.SL29.shp, EEULFast.SL29.mulT, Bool.and_eq_true, beq_iff_eq, List.length_map,
    List.all_eq_true, List.mem_map] at *
  refine ⟨hA.1, ?_⟩
  rintro r ⟨a, _, rfl⟩; simpa using hB.1

/-- **Meaning of the product**: `mulT A Bt = A Btᵀ`. -/
lemma ofRowsR_mulT {m n k : ℕ} {A Bt : List (List ℤ)} (hA : EEULFast.SL29.shp m k A = true)
    (hB : EEULFast.SL29.shp n k Bt = true) :
    ofRowsR m n (EEULFast.SL29.mulT A Bt) = ofRowsR m k A * (ofRowsR n k Bt)ᵀ := by
  ext i j
  rw [mulR_apply (shp_iff ▸ hA) (shp_iff ▸ hB)]
  simp only [ofRowsR, of_apply, EEULFast.SL29.mulT]
  rw [getD_map_lt A _ [] [] (by rw [shp_len hA]; exact i.2)]
  rw [getD_map_lt Bt _ 0 [] (by rw [shp_len hB]; exact j.2), fdot_eq]

/-- Shape of a transpose. -/
lemma shp_trL {m n : ℕ} {A : List (List ℤ)} (hA : EEULFast.SL29.shp m n A = true) :
    EEULFast.SL29.shp n m (EEULFast.SL29.trL n A) = true := by
  simp only [EEULFast.SL29.shp, EEULFast.SL29.trL, Bool.and_eq_true, beq_iff_eq, List.length_map,
    List.length_range, List.all_eq_true, List.mem_map, List.mem_range] at *
  refine ⟨trivial, ?_⟩
  rintro r ⟨j, _, rfl⟩; simpa using hA.1

/-- **Meaning of the transpose**. -/
lemma ofRowsR_trL {m n : ℕ} {A : List (List ℤ)} (hA : EEULFast.SL29.shp m n A = true) :
    ofRowsR n m (EEULFast.SL29.trL n A) = (ofRowsR m n A)ᵀ := by
  ext j i
  simp only [ofRowsR, of_apply, transpose_apply, EEULFast.SL29.trL]
  rw [getD_map_lt (List.range n) _ [] 0 (by simp)]
  rw [getD_map_lt A _ 0 [] (by rw [shp_len hA]; exact i.2)]
  simp [List.getD_eq_getElem]

/-- **Meaning of the vector-matrix product**. -/
lemma toV_vecMat {m n : ℕ} {v : List ℤ} {M : List (List ℤ)} (hv : v.length = m)
    (hM : EEULFast.SL29.shp m n M = true) :
    toV n (EEULFast.SL29.vecMat n v M) = toV m v ᵥ* ofRowsR m n M := by
  ext j
  have hT := shp_trL hM
  simp only [toV, EEULFast.SL29.vecMat]
  rw [getD_map_lt _ _ 0 [] (by rw [shp_len hT]; exact j.2), fdot_eq,
    dotL_eq m _ _ hv (shp_row hT j.2)]
  simp only [vecMul, dotProduct]
  apply Finset.sum_congr rfl; intro i _
  have := congrFun (congrFun (ofRowsR_trL hM) j) i
  simp only [ofRowsR, of_apply, transpose_apply] at this
  rw [this]; rfl

lemma vecMat_length {n : ℕ} (v : List ℤ) (M : List (List ℤ)) : (EEULFast.SL29.vecMat n v M).length = n := by
  simp [EEULFast.SL29.vecMat, EEULFast.SL29.trL]

lemma modV_length (v : List ℤ) : (EEULFast.SL29.modV v).length = v.length := by simp [EEULFast.SL29.modV]

lemma toV_modV {n : ℕ} (v : List ℤ) (hv : v.length = n) (j : Fin n) :
    toV n (EEULFast.SL29.modV v) j = toV n v j % 29 := by
  simp only [toV, EEULFast.SL29.modV]
  rw [getD_map_lt v _ 0 0 (by rw [hv]; exact j.2)]

/-- Sums, scalar multiples and the identity matrix. -/
lemma ofRowsR_addL {m n : ℕ} {A B : List (List ℤ)} (hA : EEULFast.SL29.shp m n A = true)
    (hB : EEULFast.SL29.shp m n B = true) :
    ofRowsR m n (EEULFast.SL29.addL A B) = ofRowsR m n A + ofRowsR m n B := by
  ext i j
  simp only [ofRowsR, of_apply, Matrix.add_apply, EEULFast.SL29.addL]
  have hi1 : i.1 < A.length := by rw [shp_len hA]; exact i.2
  have hi2 : i.1 < B.length := by rw [shp_len hB]; exact i.2
  have hj1 : j.1 < A[i.1].length := by have := shp_row hA i.2; rw [List.getD_eq_getElem _ _ hi1] at this; omega
  have hj2 : j.1 < B[i.1].length := by have := shp_row hB i.2; rw [List.getD_eq_getElem _ _ hi2] at this; omega
  simp [List.getD_eq_getElem, hi1, hi2, hj1, hj2, List.getElem_zipWith]

lemma ofRowsR_scaleL {m n : ℕ} (c : ℤ) {A : List (List ℤ)} (hA : EEULFast.SL29.shp m n A = true) :
    ofRowsR m n (EEULFast.SL29.scaleL c A) = c • ofRowsR m n A := by
  ext i j
  simp only [ofRowsR, of_apply, Matrix.smul_apply, smul_eq_mul, EEULFast.SL29.scaleL]
  have hi : i.1 < A.length := by rw [shp_len hA]; exact i.2
  rw [getD_map_lt A _ [] [] hi]
  rw [getD_map_lt _ _ 0 0 (by rw [shp_row hA i.2]; exact j.2)]

lemma ofRowsR_idL (n : ℕ) : ofRowsR n n (EEULFast.SL29.idL n) = 1 := by
  ext i j
  simp only [ofRowsR, of_apply, EEULFast.SL29.idL]
  rw [getD_map_lt (List.range n) _ [] 0 (by simp), getD_map_lt (List.range n) _ 0 0 (by simp)]
  simp [List.getD_eq_getElem, one_apply, Fin.ext_iff]

/-- If `modM A = modM B`, then `A` and `B` are entrywise congruent mod 29. -/
lemma modEq_of_modM {m n : ℕ} {A B : List (List ℤ)} (hA : EEULFast.SL29.shp m n A = true)
    (hB : EEULFast.SL29.shp m n B = true) (h : EEULFast.SL29.modM A = EEULFast.SL29.modM B) (i : Fin m) (j : Fin n) :
    ofRowsR m n A i j ≡ ofRowsR m n B i j [ZMOD 29] := by
  have := congrArg (fun M => (M.getD i []).getD j 0) h
  simp only [EEULFast.SL29.modM, EEULFast.SL29.modV] at this
  have hi1 : i.1 < A.length := by rw [shp_len hA]; exact i.2
  have hi2 : i.1 < B.length := by rw [shp_len hB]; exact i.2
  rw [getD_map_lt A _ [] [] hi1, getD_map_lt B _ [] [] hi2] at this
  simp only [EEULFast.SL29.modV] at this
  rw [getD_map_lt _ _ 0 0 (by rw [shp_row hA i.2]; exact j.2),
    getD_map_lt _ _ 0 0 (by rw [shp_row hB i.2]; exact j.2)] at this
  exact this

/-- If `modM A = idL n`, then `A ≡ I (mod 29)`. -/
lemma modEq_one_of_modM {n : ℕ} {A : List (List ℤ)} (hA : EEULFast.SL29.shp n n A = true)
    (h : EEULFast.SL29.modM A = EEULFast.SL29.idL n) (i j : Fin n) :
    ofRowsR n n A i j ≡ (1 : Matrix (Fin n) (Fin n) ℤ) i j [ZMOD 29] := by
  have := congrArg (fun M => (M.getD i []).getD j 0) h
  simp only [EEULFast.SL29.modM, EEULFast.SL29.modV, EEULFast.SL29.idL] at this
  have hi1 : i.1 < A.length := by rw [shp_len hA]; exact i.2
  rw [getD_map_lt A _ [] [] hi1] at this
  simp only [EEULFast.SL29.modV] at this
  rw [getD_map_lt _ _ 0 0 (by rw [shp_row hA i.2]; exact j.2),
    getD_map_lt (List.range n) _ [] 0 (by simp), getD_map_lt (List.range n) _ 0 0 (by simp)] at this
  simp only [List.getD_eq_getElem _ _ (show i.1 < (List.range n).length by simp),
    List.getD_eq_getElem _ _ (show j.1 < (List.range n).length by simp), List.getElem_range] at this
  simp only [ofRowsR, of_apply, one_apply, Fin.ext_iff]
  unfold Int.ModEq; rw [this]; split_ifs <;> rfl

end EEUL.SL29
