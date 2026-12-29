/-
# Basic lattice lemmas and "computable criteria"

The definitions in `Defs.lean` are written in a form faithful to the concepts ("for all points ...",
"for all maps ..."). This file proves criteria that reduce them to checks of finitely many entries
of the Gram matrix.

* `isEven_iff_diag`            even ⇔ all diagonal entries are even
* `isUnimodular_iff_isUnit_det` unimodular ⇔ det G is a unit of ℤ (= ±1)
* `isLattice_of_factor`        certificate of positive definiteness (decomposition into a sum of squares)
* `IsLattice.two_le_qnorm`     in an even lattice, nonzero points have norm at least 2
-/
import EEUL.Defs

namespace EEUL

open Matrix

variable {n : ℕ} {G : Gram n}

/-! ## Basic properties of the inner product -/

lemma form_add_left (G : Gram n) (x y z : Fin n → ℤ) :
    form G (x + y) z = form G x z + form G y z := by
  simp [form, add_dotProduct]

lemma form_add_right (G : Gram n) (x y z : Fin n → ℤ) :
    form G x (y + z) = form G x y + form G x z := by
  simp [form, mulVec_add, dotProduct_add]

/-- If the Gram matrix is symmetric, so is the inner product. -/
lemma form_comm (h : ∀ i j, G i j = G j i) (x y : Fin n → ℤ) : form G x y = form G y x := by
  have hT : Gᵀ = G := by ext i j; exact h j i
  unfold form
  rw [dotProduct_mulVec, ← mulVec_transpose, hT, dotProduct_comm]

/-- `(x+y, x+y) = (x,x) + (y,y) + 2(x,y)`. -/
lemma qnorm_add (h : ∀ i j, G i j = G j i) (x y : Fin n → ℤ) :
    qnorm G (x + y) = qnorm G x + qnorm G y + 2 * form G x y := by
  simp only [qnorm, form_add_left, form_add_right, form_comm h y x]
  ring

lemma qnorm_neg (G : Gram n) (x : Fin n → ℤ) : qnorm G (-x) = qnorm G x := by
  simp [qnorm, form, mulVec_neg]

lemma qnorm_zero (G : Gram n) : qnorm G 0 = 0 := by
  simp [qnorm, form]

/-- The norm of the `i`-th basis vector is the diagonal entry `G i i`. -/
lemma qnorm_single (G : Gram n) (i : Fin n) : qnorm G (Pi.single i 1) = G i i := by
  simp [qnorm, form]

/-- An integer vector is a sum of integer multiples of the basis vectors. -/
lemma eq_sum_single (x : Fin n → ℤ) : x = ∑ i, x i • (Pi.single i (1 : ℤ) : Fin n → ℤ) := by
  ext j
  simp [Finset.sum_apply, Pi.single_apply]

/-! ## Even ⇔ diagonal entries are even -/

/-- **Criterion for even lattices.** For a symmetric Gram matrix,
"every point has even norm" ⇔ "all diagonal entries (= norms of the basis vectors) are even".

Proof: (⇒) Apply it to the basis vectors.
(⇐) The set of points of even norm is closed under sums and negation, by
`(x+y,x+y) = (x,x)+(y,y)+2(x,y)`. It contains the basis vectors, so it is everything. -/
theorem isEven_iff_diag (h : ∀ i j, G i j = G j i) : IsEven G ↔ ∀ i, Even (G i i) := by
  constructor
  · intro hE i
    simpa [qnorm_single] using hE (Pi.single i 1)
  · intro hd
    let H : AddSubgroup (Fin n → ℤ) :=
      { carrier := {x | Even (qnorm G x)}
        zero_mem' := by simp [qnorm_zero]
        add_mem' := by
          intro x y hx hy
          change Even (qnorm G x) at hx; change Even (qnorm G y) at hy
          change Even (qnorm G (x + y))
          rw [qnorm_add h]
          exact (hx.add hy).add (even_two_mul _)
        neg_mem' := by
          intro x hx
          simpa [qnorm_neg] using hx }
    intro x
    have hx : x ∈ H := by
      rw [eq_sum_single x]
      refine H.sum_mem fun i _ => H.zsmul_mem ?_ _
      show Even (qnorm G (Pi.single i 1))
      rw [qnorm_single]
      exact hd i
    exact hx

/-! ## Unimodular ⇔ det = ±1 -/

/-- An additive map `φ : ℤⁿ → ℤ` is the dot product ("sum of componentwise products") with the vector
of its values on the basis vectors. -/
lemma addMonoidHom_eq_dotProduct (φ : (Fin n → ℤ) →+ ℤ) (x : Fin n → ℤ) :
    φ x = x ⬝ᵥ (fun i => φ (Pi.single i 1)) := by
  conv_lhs => rw [eq_sum_single x]
  rw [map_sum]
  simp only [map_zsmul, smul_eq_mul, dotProduct]

lemma eq_of_forall_dotProduct_eq {c d : Fin n → ℤ} (h : ∀ x : Fin n → ℤ, x ⬝ᵥ c = x ⬝ᵥ d) :
    c = d := by
  funext i
  simpa using h (Pi.single i 1)

/-- Unimodular ⇔ the map `y ↦ G y` is a bijection from ℤⁿ to ℤⁿ. -/
theorem isUnimodular_iff_bijective (G : Gram n) :
    IsUnimodular G ↔ Function.Bijective G.mulVec := by
  rw [Function.bijective_iff_existsUnique]
  constructor
  · intro h c
    let φ : (Fin n → ℤ) →+ ℤ :=
      { toFun := fun x => x ⬝ᵥ c
        map_zero' := by simp
        map_add' := by intro x y; simp [add_dotProduct] }
    obtain ⟨y, hy, huniq⟩ := h φ
    refine ⟨y, (eq_of_forall_dotProduct_eq hy).symm, ?_⟩
    intro z hz
    exact huniq z (fun x => by show x ⬝ᵥ c = form G x z; rw [form, hz])
  · intro h φ
    obtain ⟨y, hy, huniq⟩ := h (fun i => φ (Pi.single i 1))
    refine ⟨y, fun x => by rw [addMonoidHom_eq_dotProduct φ x, form, hy], ?_⟩
    intro z hz
    refine huniq z (eq_of_forall_dotProduct_eq fun x => ?_).symm
    rw [← addMonoidHom_eq_dotProduct φ x]
    exact hz x

/-- **Criterion for unimodular lattices.** Unimodular ⇔ `det G` is a unit of ℤ. -/
theorem isUnimodular_iff_isUnit_det (G : Gram n) : IsUnimodular G ↔ IsUnit G.det := by
  rw [isUnimodular_iff_bijective, ← Matrix.isUnit_iff_isUnit_det]
  constructor
  · intro h
    exact Matrix.mulVec_surjective_iff_isUnit.mp h.2
  · intro h
    exact ⟨Matrix.mulVec_injective_of_isUnit h, Matrix.mulVec_surjective_iff_isUnit.mpr h⟩

/-- Unimodular ⇔ `det G = 1` or `det G = -1`.
(If `G` is positive definite then `det G > 0`, so in fact `det G = 1`, but that part is not
formalized yet.) -/
theorem isUnimodular_iff_det (G : Gram n) : IsUnimodular G ↔ G.det = 1 ∨ G.det = -1 := by
  rw [isUnimodular_iff_isUnit_det, Int.isUnit_iff]

/-- Exhibiting an inverse matrix (with integer entries) proves unimodularity. -/
theorem isUnimodular_of_mul_eq_one {H : Gram n} (h : G * H = 1) : IsUnimodular G := by
  rw [isUnimodular_iff_isUnit_det]
  exact Matrix.isUnit_det_of_right_inverse h

/-! ## Certificate of positive definiteness -/

/-- **Certificate of positive definiteness.** If there are an integer `c > 0`, an integer matrix `P`
and positive integers `d₁, …, d_m` with `c·G = Pᵀ diag(d) P`, then `c·(x,x) = Σₖ dₖ·((Px)ₖ)²` is a
sum of squares. If moreover there is `Q` with `Q P = e·1` (`e ≠ 0`), then `x ≠ 0 ⇒ Px ≠ 0`, so
`(x,x) > 0`.

Geometric meaning (when `d = 1`): the columns of `P` are `√c` times the coordinates of the basis
vectors. It is a certificate that "the lattice lies in Euclidean space". -/
theorem isLattice_of_factor (hs : ∀ i j, G i j = G j i) {m : ℕ}
    (P : Matrix (Fin m) (Fin n) ℤ) (d : Fin m → ℤ) (Q : Matrix (Fin n) (Fin m) ℤ) (c e : ℤ)
    (hc : 0 < c) (hd : ∀ k, 0 < d k) (he : e ≠ 0)
    (hP : c • G = Pᵀ * diagonal d * P) (hQ : Q * P = e • (1 : Matrix (Fin n) (Fin n) ℤ)) :
    IsLattice G := by
  refine ⟨hs, fun x hx => ?_⟩
  have key : c * qnorm G x = ∑ k, d k * (P *ᵥ x) k ^ 2 := by
    have h1 : c * qnorm G x = x ⬝ᵥ ((c • G) *ᵥ x) := by
      unfold qnorm form
      rw [smul_mulVec, dotProduct_smul, smul_eq_mul]
    rw [h1, hP, ← mulVec_mulVec, ← mulVec_mulVec, dotProduct_mulVec, vecMul_transpose]
    simp only [dotProduct, mulVec_diagonal]
    exact Finset.sum_congr rfl fun k _ => by ring
  have hPx : P *ᵥ x ≠ 0 := by
    intro h0
    apply hx
    have h2 : (Q * P) *ᵥ x = 0 := by rw [← mulVec_mulVec, h0, mulVec_zero]
    rw [hQ, smul_mulVec, one_mulVec] at h2
    funext i
    have := congrFun h2 i
    simpa [he] using this
  obtain ⟨k, hk⟩ : ∃ k, (P *ᵥ x) k ≠ 0 := by
    by_contra hcon
    simp only [not_exists, not_not] at hcon
    exact hPx (funext hcon)
  have hpos : 0 < ∑ k, d k * (P *ᵥ x) k ^ 2 :=
    Finset.sum_pos' (fun j _ => mul_nonneg (hd j).le (sq_nonneg _))
      ⟨k, Finset.mem_univ k, mul_pos (hd k) (by positivity)⟩
  rw [← key] at hpos
  exact (mul_pos_iff_of_pos_left hc).mp hpos

/-! ## The minimum of an even lattice is at least 2 -/

/-- In an even lattice, nonzero points have norm at least 2 (being positive and even). -/
theorem IsLattice.two_le_qnorm (hL : IsLattice G) (hE : IsEven G) (x : Fin n → ℤ) (hx : x ≠ 0) :
    2 ≤ qnorm G x := by
  have h1 := hL.pos x hx
  obtain ⟨r, hr⟩ := hE x
  omega

end EEUL
