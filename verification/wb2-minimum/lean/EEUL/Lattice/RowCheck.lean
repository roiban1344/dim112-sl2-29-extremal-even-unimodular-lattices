/-
# Verifying identities of large integer matrices with certificates and checkers

Matrices and intermediate results (certificates) computed outside Lean (Python / Sage) are passed
as lists of integers, and the Lean kernel only does the "checking". The checkers (`rowOK`,
`transOK`, ...) are proved correct once (proof by reflection).
`native_decide` (which trusts compilation to machine code) is not used.

Convention: a matrix is passed as a list of lists (the list of its rows) and `ofRows n A` views it
as an `n × n` matrix (missing entries are 0). The `(i, j)` entry of `A Bᵀ` is the dot product of
row i of `A` and row j of `B`, so it is expressed by dot products of rows alone.
-/
import EEUL.Lattice.Basic
import EEUL.Lattice.RowCheckCore

namespace EEUL.RowCheck

open Matrix

/-- View a list of lists as an `n × n` integer matrix. -/
def ofRows (n : ℕ) (A : List (List ℤ)) : Matrix (Fin n) (Fin n) ℤ :=
  Matrix.of fun i j => (A.getD i []).getD j 0

lemma dotL_eq (n : ℕ) : ∀ (a b : List ℤ), a.length = n → b.length = n →
    dotL a b = ∑ k : Fin n, a.getD k 0 * b.getD k 0 := by
  induction n with
  | zero =>
    intro a b ha hb
    rw [List.length_eq_zero_iff] at ha hb
    subst ha hb
    simp [dotL]
  | succ n ih =>
    intro a b ha hb
    cases a with
    | nil => simp at ha
    | cons x as =>
      cases b with
      | nil => simp at hb
      | cons y bs =>
        simp only [List.length_cons, Nat.add_right_cancel_iff] at ha hb
        rw [Fin.sum_univ_succ, dotL, ih as bs ha hb]
        simp

lemma row_length {n : ℕ} {A : List (List ℤ)} (h : shapeOK n A = true) {i : ℕ} (hi : i < n) :
    (A.getD i []).length = n := by
  simp only [shapeOK, Bool.and_eq_true, beq_iff_eq, List.all_eq_true] at h
  obtain ⟨hl, hr⟩ := h
  have hi' : i < A.length := hl ▸ hi
  rw [List.getD_eq_getElem _ _ hi']
  simpa using hr _ (List.getElem_mem hi')

/-- **Correctness of the checker (product).** If the shapes are right and every row check passes,
then `A Bᵀ = P`. -/
theorem mul_transpose_eq {n : ℕ} {A B P : List (List ℤ)} (hA : shapeOK n A = true)
    (hB : shapeOK n B = true) (h : ∀ i : Fin n, rowOK n A B P i = true) :
    ofRows n A * (ofRows n B)ᵀ = ofRows n P := by
  ext i j
  simp only [mul_apply, transpose_apply, ofRows, of_apply]
  rw [← dotL_eq n _ _ (row_length hA i.2) (row_length hB j.2)]
  have := h i
  simp only [rowOK, List.all_eq_true, List.mem_range, beq_iff_eq] at this
  exact this j j.2

theorem eq_transpose {n : ℕ} {A B : List (List ℤ)} (h : transOK n A B = true) :
    ofRows n A = (ofRows n B)ᵀ := by
  ext i j
  simp only [transOK, List.all_eq_true, List.mem_range, beq_iff_eq] at h
  simp only [ofRows, of_apply, transpose_apply]
  exact h i i.2 j j.2

theorem eq_smul {n : ℕ} {c : ℤ} {A B : List (List ℤ)} (h : scaledOK n c A B = true) :
    ofRows n B = c • ofRows n A := by
  ext i j
  simp only [scaledOK, List.all_eq_true, List.mem_range, beq_iff_eq] at h
  simp only [ofRows, of_apply, Matrix.smul_apply, smul_eq_mul]
  exact h i i.2 j j.2

theorem eq_scalar {n : ℕ} {c : ℤ} {A : List (List ℤ)} (h : scalarOK n c A = true) :
    ofRows n A = c • (1 : Matrix (Fin n) (Fin n) ℤ) := by
  ext i j
  simp only [scalarOK, List.all_eq_true, List.mem_range, beq_iff_eq] at h
  have := h i i.2 j j.2
  simp only [ofRows, of_apply, Matrix.smul_apply, one_apply, smul_eq_mul]
  rw [this]
  by_cases hij : i = j
  · subst hij; simp
  · have : (i : ℕ) ≠ j := fun h' => hij (Fin.ext h')
    simp [hij, this]

theorem diag_even {n : ℕ} {A : List (List ℤ)} (h : diagEvenOK n A = true) (i : Fin n) :
    Even (ofRows n A i i) := by
  simp only [diagEvenOK, List.all_eq_true, List.mem_range, beq_iff_eq] at h
  simp only [ofRows, of_apply]
  exact Int.even_iff.mpr (h i i.2)

/-! ## Row-by-row checks (for large matrices: one lemma per row keeps the kernel's work small) -/

theorem eq_transpose_rows {n : ℕ} {A B : List (List ℤ)} (h : ∀ i : Fin n, transRow n A B i = true) :
    ofRows n A = (ofRows n B)ᵀ := by
  ext i j
  have := h i
  simp only [transRow, List.all_eq_true, List.mem_range, beq_iff_eq] at this
  simp only [ofRows, of_apply, transpose_apply]
  exact this j j.2

theorem eq_smul_rows {n : ℕ} {c : ℤ} {A B : List (List ℤ)} (h : ∀ i : Fin n, scaledRow n c A B i = true) :
    ofRows n B = c • ofRows n A := by
  ext i j
  have := h i
  simp only [scaledRow, List.all_eq_true, List.mem_range, beq_iff_eq] at this
  simp only [ofRows, of_apply, Matrix.smul_apply, smul_eq_mul]
  exact this j j.2

theorem eq_scalar_rows {n : ℕ} {c : ℤ} {A : List (List ℤ)} (h : ∀ i : Fin n, scalarRow n c A i = true) :
    ofRows n A = c • (1 : Matrix (Fin n) (Fin n) ℤ) := by
  apply eq_scalar
  simp only [scalarOK, List.all_eq_true, List.mem_range]
  intro i hi
  have := h ⟨i, hi⟩
  simpa [scalarRow, List.all_eq_true, List.mem_range] using this

end EEUL.RowCheck
