import Mathlib

/-!
# `L112.15`, norm 8: the deduction from the searches (`prop:n8` and the lemmas before it)

Abstract setting. `L` stands for the even unimodular lattice `L′` (the 29-neighbour), `H ⊂ L′`
for `H = L ∩ L′`, `C` for the element of order 29, `J` for the involution of `L′`. Maps act on
the left (the paper writes `x C`). `Cp j = C ^ j.val` for `j : ZMod 29`.

What is assumed is the list of identities checked by `check_matrices` and the outcome of each
search, stated as a hypothesis in the form in which the paper uses it. What is proved is that
these imply "`H` has no vector of norm 8". The theorem `no_norm8` is the content of
`prop:n8` together with `lem:signed`, `lem:parity`, `lem:small`, `prop:refl`, `lem:edge` and the
exchange of the two endpoints `(7,5) ↦ (5,7)`. Labels are those of the LaTeX source of the paper.
-/

namespace Audit.L15

open Finset

/-- The fixed data of `ssec:min15-data` and the identities checked for them. -/
structure Setting (L : Type*) [AddCommGroup L] where
  B : L →+ L →+ ℤ
  symm : ∀ x y, B x y = B y x
  C : AddMonoid.End L
  J : AddMonoid.End L
  H : AddSubgroup L
  C_iso : ∀ x y, B (C x) (C y) = B x y
  J_iso : ∀ x y, B (J x) (J y) = B x y
  J_inv : ∀ x, J (J x) = x
  C29 : C ^ 29 = 1
  /-- `J C J = C⁻¹`, written `J ∘ C = C²⁸ ∘ J`. -/
  JC : ∀ x, J (C x) = (C ^ 28) (J x)
  /-- `∑ₖ Cᵏ = 0` (no nonzero fixed vector). -/
  sumC : ∀ x, ∑ k : ZMod 29, (C ^ k.val) x = 0
  C_H : ∀ x ∈ H, C x ∈ H
  /-- `(L_s, N)` is integral: `B` is even on `L_s = {u : J u = s u}` (`lem:parity`). -/
  even_s : ∀ s : ℤ, (s = 1 ∨ s = -1) → ∀ u v, J u = s • u → J v = s • v → B u v % 2 = 0

theorem End_mul {L : Type*} [AddCommGroup L] (f g : AddMonoid.End L) (x : L) :
    (f * g) x = f (g x) := rfl

namespace Setting
variable {L : Type*} [AddCommGroup L] (S : Setting L)

def q (x : L) : ℤ := S.B x x
/-- `N u = q(u)/2` on the signed lattices. -/
def N (u : L) : ℤ := S.B u u / 2
def Cp (j : ZMod 29) : AddMonoid.End L := S.C ^ j.val
/-- The signed component `u^s(y) = y + s J y`. -/
def u (s : ℤ) (y : L) : L := y + s • S.J y
/-- `a_j(x) = B(C^j x, J C^j x)`. -/
def a (x : L) (j : ZMod 29) : ℤ := S.B (S.Cp j x) (S.J (S.Cp j x))

theorem pow_mod29 (n : ℕ) : S.C ^ n = S.C ^ (n % 29) := by
  conv_lhs => rw [← Nat.div_add_mod n 29, pow_add, pow_mul, S.C29, one_pow, one_mul]

theorem Cp_add (j k : ZMod 29) (x : L) : S.Cp j (S.Cp k x) = S.Cp (j + k) x := by
  unfold Cp
  rw [← End_mul, ← pow_add, S.pow_mod29, ZMod.val_add]

theorem Cp_zero (x : L) : S.Cp 0 x = x := by simp [Cp]

theorem pow_iso (n : ℕ) (x y : L) : S.B ((S.C ^ n) x) ((S.C ^ n) y) = S.B x y := by
  induction n with
  | zero => simp
  | succ n ih => rw [pow_succ', End_mul, End_mul, S.C_iso, ih]

theorem Cp_iso (j : ZMod 29) (x y : L) : S.B (S.Cp j x) (S.Cp j y) = S.B x y := S.pow_iso _ x y

theorem J_pow (n : ℕ) (x : L) : S.J ((S.C ^ n) x) = (S.C ^ (28 * n)) (S.J x) := by
  induction n generalizing x with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, End_mul, ih, S.JC, ← End_mul, ← pow_add]
    ring_nf

theorem J_Cp (j : ZMod 29) (x : L) : S.J (S.Cp j x) = S.Cp (-j) (S.J x) := by
  unfold Cp
  rw [S.J_pow, S.pow_mod29, S.pow_mod29 (-j).val]
  congr 2
  have : (-j : ZMod 29) = 28 * j := by
    have : (28 : ZMod 29) = -1 := by decide
    rw [this]; ring
  rw [this, ZMod.val_mul, show ZMod.val (28 : ZMod 29) = 28 from rfl, Nat.mod_mod]

theorem Cp_H (j : ZMod 29) (x : L) (hx : x ∈ S.H) : S.Cp j x ∈ S.H := by
  unfold Cp
  induction j.val with
  | zero => simpa using hx
  | succ n ih => rw [pow_succ', End_mul]; exact S.C_H _ ih

theorem q_Cp (j : ZMod 29) (x : L) : S.q (S.Cp j x) = S.q x := S.Cp_iso j x x

theorem B_J_symm (y : L) : S.B (S.J y) y = S.B y (S.J y) := S.symm _ _

/-- **`lem:signed`.** `q(u^s(y)) = 2 q(y) + 2 s B(y, J y)` for `s = ±1`. -/
theorem q_u (s : ℤ) (hs : s = 1 ∨ s = -1) (y : L) :
    S.q (S.u s y) = 2 * S.q y + 2 * s * S.B y (S.J y) := by
  have hJ := S.J_iso y y
  unfold q u
  simp only [map_add, AddMonoidHom.add_apply, map_zsmul, AddMonoidHom.smul_apply, smul_eq_mul]
  rw [hJ, S.B_J_symm]
  rcases hs with rfl | rfl <;> ring

theorem J_u (s : ℤ) (hs : s = 1 ∨ s = -1) (y : L) : S.J (S.u s y) = s • S.u s y := by
  unfold u
  rw [map_add, map_zsmul, S.J_inv, smul_add, smul_smul]
  rcases hs with rfl | rfl <;> simp [add_comm]

theorem q_even_s (s : ℤ) (hs : s = 1 ∨ s = -1) (y : L) : S.q (S.u s y) % 2 = 0 :=
  S.even_s s hs _ _ (S.J_u s hs y) (S.J_u s hs y)

/-- `N(u^s(C^j x)) = q(x) + s a_j(x)`. -/
theorem N_u (s : ℤ) (hs : s = 1 ∨ s = -1) (x : L) (j : ZMod 29) :
    S.N (S.u s (S.Cp j x)) = S.q x + s * S.a x j := by
  unfold N
  have := S.q_u s hs (S.Cp j x)
  unfold q at this; rw [this]
  unfold a q; rw [S.Cp_iso, mul_assoc (2 : ℤ) s]; omega

/-- Translation of the profile: `a_j(C^c x) = a_{j+c}(x)`. -/
theorem a_Cp (x : L) (c j : ZMod 29) : S.a (S.Cp c x) j = S.a x (j + c) := by
  unfold a; rw [S.Cp_add]

/-- **`lem:signed`**, last part: `∑ⱼ aⱼ = 0`. -/
theorem sum_a (x : L) : ∑ j : ZMod 29, S.a x j = 0 := by
  have h1 : ∀ j : ZMod 29, S.a x j = S.B (S.Cp (2 * j) x) (S.J x) := by
    intro j
    unfold a
    rw [S.J_Cp, ← S.Cp_iso j (S.Cp j x) (S.Cp (-j) (S.J x)), S.Cp_add, S.Cp_add]
    simp only [add_neg_cancel, S.Cp_zero]; ring_nf
  simp_rw [h1]
  rw [← AddMonoidHom.finsetSum_apply, ← map_sum]
  have hbij : ∑ j : ZMod 29, S.Cp (2 * j) x = ∑ k : ZMod 29, S.Cp k x := by
    apply Fintype.sum_bijective (fun j : ZMod 29 => 2 * j)
    · have : IsUnit (2 : ZMod 29) := by decide
      exact this.unit.mulLeft_bijective
    · intro j; rfl
  rw [hbij]
  have := S.sumC x
  unfold Cp; rw [this]; simp

/-- A multiplier: an isometry commuting with `J`, preserving `H`, with `C σ = σ C^m`. In the
paper `σ` is `a⁻¹` (or a power), which multiplies the indices by a nonzero square. -/
structure Mult (m : ZMod 29) where
  σ : AddMonoid.End L
  iso : ∀ x y, S.B (σ x) (σ y) = S.B x y
  Jc : ∀ x, S.J (σ x) = σ (S.J x)
  Cc : ∀ x, S.C (σ x) = σ (S.Cp m x)
  Hp : ∀ x ∈ S.H, σ x ∈ S.H

theorem Mult.Cp_σ {m : ZMod 29} (M : S.Mult m) (j : ZMod 29) (x : L) :
    S.Cp j (M.σ x) = M.σ (S.Cp (m * j) x) := by
  have : ∀ n : ℕ, (S.C ^ n) (M.σ x) = M.σ (S.Cp (m * (n : ZMod 29)) x) := by
    intro n
    induction n with
    | zero => simp [S.Cp_zero]
    | succ n ih =>
      rw [pow_succ', End_mul, ih, M.Cc, S.Cp_add]
      congr 2; push_cast; ring_nf
  unfold Cp at *
  rw [this j.val]
  simp

theorem Mult.a_σ {m : ZMod 29} (M : S.Mult m) (x : L) (j : ZMod 29) :
    S.a (M.σ x) j = S.a x (m * j) := by
  unfold a; rw [M.Cp_σ, M.Jc, M.iso]

theorem Mult.u_σ {m : ZMod 29} (M : S.Mult m) (s : ℤ) (y : L) : S.u s (M.σ y) = M.σ (S.u s y) := by
  unfold u; rw [M.Jc, map_add, map_zsmul]

theorem Mult.N_σ {m : ZMod 29} (M : S.Mult m) (v : L) : S.N (M.σ v) = S.N v := by
  unfold N; rw [M.iso]

theorem Mult.q_σ {m : ZMod 29} (M : S.Mult m) (v : L) : S.q (M.σ v) = S.q v := by
  unfold q; rw [M.iso]

/-! ## Masks (`lem:parity`) -/

/-- The mask of a profile at `c`: `j ↦ e(c+j) + e(c-j)`, `j = 1, …, 14`. -/
def maskP (e : ZMod 29 → ZMod 2) (c : ZMod 29) : Fin 14 → ZMod 2 :=
  fun j => e (c + ((j : ℕ) + 1 : ℕ)) + e (c - ((j : ℕ) + 1 : ℕ))

/-- The mask of a vector `v` of `L_s`: `j ↦ N(C^j v + C^{-j} v) mod 2`. -/
def maskL (v : L) : Fin 14 → ZMod 2 :=
  fun j => ((S.N (S.Cp ((j : ℕ) + 1 : ℕ) v + S.Cp (-(((j : ℕ) + 1 : ℕ) : ZMod 29)) v) : ℤ) : ZMod 2)

def prof (x : L) : ZMod 29 → ZMod 2 := fun j => ((S.a x j : ℤ) : ZMod 2)

/-- `C^j u^s(y) + C^{-j} u^s(y) = u^s(C^j y) + u^s(C^{-j} y)`. -/
theorem sum_u (s : ℤ) (j : ZMod 29) (y : L) :
    S.Cp j (S.u s y) + S.Cp (-j) (S.u s y) = S.u s (S.Cp j y) + S.u s (S.Cp (-j) y) := by
  unfold u
  simp only [map_add, map_zsmul, S.J_Cp, neg_neg]
  abel

theorem N_add_s (s : ℤ) (hs : s = 1 ∨ s = -1) (v w : L) (hv : S.J v = s • v) (hw : S.J w = s • w) :
    ((S.N (v + w) : ℤ) : ZMod 2) = ((S.N v : ℤ) : ZMod 2) + ((S.N w : ℤ) : ZMod 2) := by
  have e1 := S.even_s s hs v v hv hv
  have e2 := S.even_s s hs w w hw hw
  have e3 := S.even_s s hs v w hv hw
  have hexp : S.B (v + w) (v + w) = S.B v v + S.B w w + 2 * S.B v w := by
    simp only [map_add, AddMonoidHom.add_apply]; rw [S.symm w v]; ring
  unfold N; rw [hexp]
  have : (S.B v v + S.B w w + 2 * S.B v w) / 2 = S.B v v / 2 + S.B w w / 2 + S.B v w := by omega
  rw [this]; push_cast
  have h3 : ((S.B v w : ℤ) : ZMod 2) = 0 := by
    rw [ZMod.intCast_zmod_eq_zero_iff_dvd]; omega
  rw [h3, add_zero]

theorem J_Cp_u (s : ℤ) (hs : s = 1 ∨ s = -1) (j : ZMod 29) (y : L) :
    S.J (S.u s (S.Cp j y)) = s • S.u s (S.Cp j y) := S.J_u s hs _

/-- **`lem:parity`.** The mask of `u^s(y)` is the mask of the profile of `y` at 0. -/
theorem maskL_u (s : ℤ) (hs : s = 1 ∨ s = -1) (y : L) :
    S.maskL (S.u s y) = maskP (S.prof y) 0 := by
  funext j
  unfold maskL maskP prof
  set k : ZMod 29 := (((j : ℕ) + 1 : ℕ) : ZMod 29)
  rw [S.sum_u, S.N_add_s s hs _ _ (S.J_Cp_u s hs _ _) (S.J_Cp_u s hs _ _), S.N_u s hs y k,
    S.N_u s hs y (-k)]
  simp only [zero_add, zero_sub]
  push_cast
  have h2 : ((S.q y : ℤ) : ZMod 2) + (S.q y : ZMod 2) = 0 := by
    rw [← two_mul]; exact (by decide : (2 : ZMod 2) = 0) ▸ zero_mul _
  have hs2 : ((s : ℤ) : ZMod 2) = 1 := by rcases hs with rfl | rfl <;> decide
  rw [hs2]; linear_combination h2

/-! ## Profiles -/

/-- An even profile symmetric about 0 vanishes at 0. -/
theorem sym_zero (e : ZMod 29 → ZMod 2) (hsum : ∑ j, e j = 0) (hsym : ∀ j, e j = e (-j)) :
    e 0 = 0 := by
  have hsplit : ∑ j, e j = e 0 + ∑ j ∈ univ.erase 0, e j := by
    rw [add_comm, Finset.sum_erase_add _ _ (mem_univ 0)]
  have hinv : ∑ j ∈ univ.erase (0 : ZMod 29), e j = 0 := by
    refine Finset.sum_involution (fun j _ => -j) ?_ ?_ ?_ ?_
    · intro j _; rw [← hsym j, ← two_mul]; exact (by decide : (2 : ZMod 2) = 0) ▸ zero_mul _
    · intro j hj _ h
      have hj0 : j ≠ 0 := Finset.ne_of_mem_erase hj
      have h2 : (2 : ZMod 29) * j = 0 := by linear_combination -h
      have key : ∀ j : ZMod 29, 2 * j = 0 → j = 0 := by decide
      exact hj0 (key j h2)
    · intro j hj
      exact mem_erase.mpr ⟨neg_ne_zero.mpr (Finset.ne_of_mem_erase hj), mem_univ _⟩
    · intro j _; simp
  rw [hsplit, hinv, add_zero] at hsum; exact hsum

/-- Every nonzero `δ ∈ 𝔽₂₉` is `m d` with `m` a nonzero square and `d ∈ {1, 2}`. -/
theorem normalize (δ : ZMod 29) (hδ : δ ≠ 0) :
    ∃ m d : ZMod 29, IsSquare m ∧ m ≠ 0 ∧ (d = 1 ∨ d = 2) ∧ δ = m * d := by
  revert δ; decide

end Setting

/-- The computed facts, as hypotheses, in the form used by `prop:n8`. -/
structure Facts {L : Type*} [AddCommGroup L] (S : Setting L) where
  /-- multipliers by every nonzero square (powers of `a⁻¹`) -/
  mult : ∀ m : ZMod 29, IsSquare m → m ≠ 0 → S.Mult m
  /-- `a⁷` inverts `C` -/
  inv : S.Mult (-1)
  /-- `pure`: no vector of norm 8 of `H` is an eigenvector of `J`. -/
  pure : ∀ y ∈ S.H, S.q y = 8 → S.J y = y ∨ S.J y = -y → False
  /-- `signed-min`: `L_±` have minimum 4 for `N`. -/
  min4 : ∀ v, (S.J v = v ∨ S.J v = -v) → v ≠ 0 → 4 ≤ S.N v
  /-- `signed-four`: no `y ∈ H` of norm 8 has a signed component of `N`-norm 4 at 0. -/
  four : ∀ y ∈ S.H, S.q y = 8 → ∀ s : ℤ, (s = 1 ∨ s = -1) → S.N (S.u s y) = 4 → False
  /-- `refl-0` -/
  refl0 : ∀ y ∈ S.H, S.q y = 8 → S.a y 0 = 0 → S.maskL (S.u 1 y) = 0 →
    S.maskL (S.u (-1) y) = 0 → False
  /-- `refl-2` -/
  refl2 : ∀ y ∈ S.H, S.q y = 8 → (S.a y 0 = 2 ∨ S.a y 0 = -2) → S.maskL (S.u 1 y) = 0 →
    S.maskL (S.u (-1) y) = 0 → False
  /-- the triangle tables -/
  T : ZMod 29 → Set ((Fin 14 → ZMod 2) × (Fin 14 → ZMod 2))
  /-- `triangle-cover` (`lem:cover`) -/
  cover : ∀ e : ZMod 29 → ZMod 2, ∑ j, e j = 0 → (¬ ∃ c, ∀ j, e (c + j) = e (c - j)) →
    ∃ p : Fin 3 → ZMod 29, Function.Injective p ∧ (∀ i, e (p i) = 1) ∧
      ∀ i i', i ≠ i' → ∀ m d : ZMod 29, IsSquare m → m ≠ 0 → (d = 1 ∨ d = 2) →
        p i' - p i = m * d →
        (Setting.maskP (fun j => e (p i + m * j)) 0, Setting.maskP (fun j => e (p i + m * j)) d)
          ∈ T d
  /-- `n8-55`, `n8-57-77`: no compatible pair lifts to a vector of norm 8. For `(5,7)` and
  `(7,7)` only pairs whose label lies in the table are assumed searched, as in the runs. The case
  `(7,5)` is not assumed; it is reduced to `(5,7)` below, through the reversed edge. -/
  pairs : ∀ y ∈ S.H, S.q y = 8 → ∀ s : ℤ, (s = 1 ∨ s = -1) → ∀ d : ZMod 29, (d = 1 ∨ d = 2) →
    (S.N (S.u s y) = 5 ∧ S.N (S.u s (S.Cp d y)) = 5) ∨
    (S.N (S.u s y) = 5 ∧ S.N (S.u s (S.Cp d y)) = 7 ∧
      (S.maskL (S.u s y), S.maskL (S.u s (S.Cp d y))) ∈ T d) ∨
    (S.N (S.u s y) = 7 ∧ S.N (S.u s (S.Cp d y)) = 7 ∧
      (S.maskL (S.u s y), S.maskL (S.u s (S.Cp d y))) ∈ T d) → False

namespace Setting
variable {L : Type*} [AddCommGroup L] (S : Setting L)

/-- **`lem:small`.** `|a_j| ≤ 3`. -/
theorem small (F : Facts S) (x : L) (hx : x ∈ S.H) (hq : S.q x = 8) (j : ZMod 29) :
    -3 ≤ S.a x j ∧ S.a x j ≤ 3 := by
  have hy : S.Cp j x ∈ S.H := S.Cp_H j x hx
  have hqy : S.q (S.Cp j x) = 8 := by rw [S.q_Cp]; exact hq
  have bound : ∀ s : ℤ, (s = 1 ∨ s = -1) → 4 ≤ S.N (S.u s (S.Cp j x)) := by
    intro s hs
    by_cases h0 : S.u s (S.Cp j x) = 0
    · exfalso
      apply F.pure _ hy hqy
      have : s • S.J (S.Cp j x) = -S.Cp j x := by
        unfold u at h0; exact eq_neg_of_add_eq_zero_right h0
      rcases hs with rfl | rfl
      · right; simpa using this
      · left; have := congrArg Neg.neg this; simpa using this
    · apply F.min4 _ _ h0
      rcases hs with rfl | rfl
      · left; have := S.J_u 1 (Or.inl rfl) (S.Cp j x); simpa using this
      · right; have := S.J_u (-1) (Or.inr rfl) (S.Cp j x); simpa using this
  have hp := bound 1 (Or.inl rfl)
  have hm := bound (-1) (Or.inr rfl)
  rw [S.N_u 1 (Or.inl rfl) x j, hq] at hp
  rw [S.N_u (-1) (Or.inr rfl) x j, hq] at hm
  have h4p : S.a x j ≠ 4 := by
    intro h; apply F.four _ hy hqy (-1) (Or.inr rfl)
    rw [S.N_u (-1) (Or.inr rfl) x j, h, hq]; norm_num
  have h4m : S.a x j ≠ -4 := by
    intro h; apply F.four _ hy hqy 1 (Or.inl rfl)
    rw [S.N_u 1 (Or.inl rfl) x j, h, hq]; norm_num
  omega

theorem prof_sum (x : L) : ∑ j, S.prof x j = 0 := by
  unfold prof
  rw [← Int.cast_sum, S.sum_a]; simp

/-- **`prop:refl`.** No vector of norm 8 of `H` has a reflection-symmetric profile. -/
theorem refl (F : Facts S) (x : L) (hx : x ∈ S.H) (hq : S.q x = 8)
    (c : ZMod 29) (hsym : ∀ j, S.prof x (c + j) = S.prof x (c - j)) : False := by
  set y := S.Cp c x
  have hy : y ∈ S.H := S.Cp_H c x hx
  have hqy : S.q y = 8 := by rw [S.q_Cp]; exact hq
  have hprof : ∀ j, S.prof y j = S.prof x (j + c) := by intro j; unfold prof; rw [S.a_Cp]
  have hsym0 : ∀ j, S.prof y j = S.prof y (-j) := by
    intro j; rw [hprof, hprof, add_comm, hsym j, sub_eq_add_neg, add_comm]
  have he0 : S.prof y 0 = 0 := sym_zero _ (S.prof_sum y) hsym0
  have hmask : ∀ s : ℤ, (s = 1 ∨ s = -1) → S.maskL (S.u s y) = 0 := by
    intro s hs; rw [S.maskL_u s hs]; funext j; unfold maskP
    simp only [zero_add, zero_sub, Pi.zero_apply]
    rw [← hsym0, ← two_mul]; exact (by decide : (2 : ZMod 2) = 0) ▸ zero_mul _
  have hsm := S.small F y hy hqy 0
  have heven : S.a y 0 % 2 = 0 := by
    unfold prof at he0; rw [ZMod.intCast_zmod_eq_zero_iff_dvd] at he0; omega
  have : S.a y 0 = 0 ∨ S.a y 0 = 2 ∨ S.a y 0 = -2 := by omega
  rcases this with h | h | h
  · exact F.refl0 y hy hqy h (hmask 1 (Or.inl rfl)) (hmask (-1) (Or.inr rfl))
  · exact F.refl2 y hy hqy (Or.inl h) (hmask 1 (Or.inl rfl)) (hmask (-1) (Or.inr rfl))
  · exact F.refl2 y hy hqy (Or.inr h) (hmask 1 (Or.inl rfl)) (hmask (-1) (Or.inr rfl))

/-- **`prop:n8`.** `H` has no vector of norm 8. -/
theorem no_norm8 (F : Facts S) (x : L) (hx : x ∈ S.H) (hq : S.q x = 8) : False := by
  set e := S.prof x
  by_cases hs : ∃ c, ∀ j, e (c + j) = e (c - j)
  · obtain ⟨c, hc⟩ := hs; exact S.refl F x hx hq c hc
  obtain ⟨p, hinj, hodd, hT⟩ := F.cover e (S.prof_sum x) hs
  -- the sign of the smaller component at an odd position
  have hodd' : ∀ i, S.a x (p i) = 1 ∨ S.a x (p i) = -1 ∨ S.a x (p i) = 3 ∨ S.a x (p i) = -3 := by
    intro i
    have h1 := hodd i; unfold e prof at h1
    have h2 := S.small F x hx hq (p i)
    have : S.a x (p i) % 2 = 1 := by
      have := (ZMod.intCast_eq_intCast_iff' (S.a x (p i)) 1 2).mp (by simpa using h1)
      omega
    omega
  let sg : Fin 3 → ℤ := fun i => if 0 < S.a x (p i) then -1 else 1
  have hsg : ∀ i, (sg i = 1 ∨ sg i = -1) := by intro i; simp only [sg]; split_ifs <;> simp
  have hsmall : ∀ i, 8 + sg i * S.a x (p i) = 5 ∨ 8 + sg i * S.a x (p i) = 7 := by
    intro i; simp only [sg]; rcases hodd' i with h | h | h | h <;> rw [h] <;> norm_num
  -- two of the three positions have the same sign
  obtain ⟨i, i', hii', hsame⟩ : ∃ i i' : Fin 3, i ≠ i' ∧ sg i = sg i' := by
    have := hsg 0; have := hsg 1; have := hsg 2
    by_cases h01 : sg 0 = sg 1
    · exact ⟨0, 1, by decide, h01⟩
    by_cases h02 : sg 0 = sg 2
    · exact ⟨0, 2, by decide, h02⟩
    exact ⟨1, 2, by decide, by omega⟩
  set s := sg i
  have hs1 : s = 1 ∨ s = -1 := hsg i
  set c := p i
  set c' := p i'
  have hδ : c' - c ≠ 0 := by
    intro h; exact hii' (hinj (sub_eq_zero.mp h).symm)
  obtain ⟨m, d, hm, hm0, hd, hmd⟩ := normalize (c' - c) hδ
  have hlab := hT i i' hii' m d hm hm0 hd hmd
  -- the normalized vector `x'' = σ_m (C^c x)`
  let M := F.mult m hm hm0
  set x2 := M.σ (S.Cp c x)
  have hx2 : x2 ∈ S.H := M.Hp _ (S.Cp_H c x hx)
  have hq2 : S.q x2 = 8 := by rw [M.q_σ, S.q_Cp, hq]
  have ha2 : ∀ j, S.a x2 j = S.a x (c + m * j) := by
    intro j; rw [M.a_σ, S.a_Cp, add_comm]
  have hN0 : S.N (S.u s x2) = 8 + s * S.a x c := by
    rw [show S.u s x2 = S.u s (S.Cp 0 x2) by rw [S.Cp_zero], S.N_u s hs1, ha2, hq2]; simp
  have hNd : S.N (S.u s (S.Cp d x2)) = 8 + s * S.a x c' := by
    rw [S.N_u s hs1, ha2, hq2]
    congr 3; rw [← hmd]; ring
  have hmask0 : S.maskL (S.u s x2) = maskP (fun j => e (c + m * j)) 0 := by
    rw [S.maskL_u s hs1]; congr 1; funext j; unfold prof; rw [ha2]; rfl
  have hmaskd : S.maskL (S.u s (S.Cp d x2)) = maskP (fun j => e (c + m * j)) d := by
    rw [S.maskL_u s hs1]; funext j; unfold maskP prof
    rw [S.a_Cp, S.a_Cp, ha2, ha2]
    simp only [e, prof]; congr 2 <;> ring_nf
  have hc5 := hsmall i
  have hc'5 := hsmall i'
  rw [← hsame] at hc'5
  rcases hc5 with h0 | h0 <;> rcases hc'5 with hd' | hd'
  · exact F.pairs x2 hx2 hq2 s hs1 d hd (Or.inl ⟨by rw [hN0]; exact h0, by rw [hNd]; exact hd'⟩)
  · exact F.pairs x2 hx2 hq2 s hs1 d hd
      (Or.inr (Or.inl ⟨by rw [hN0]; exact h0, by rw [hNd]; exact hd', by
        rw [hmask0, hmaskd]; exact hlab⟩))
  · -- `(7,5)`: exchange the two endpoints with `x ↦ a⁷ C^d x`
    let I := F.inv
    set x3 := I.σ (S.Cp d x2)
    have hx3 : x3 ∈ S.H := I.Hp _ (S.Cp_H d x2 hx2)
    have hq3 : S.q x3 = 8 := by rw [I.q_σ, S.q_Cp, hq2]
    have e0 : S.u s x3 = I.σ (S.u s (S.Cp d x2)) := by rw [I.u_σ]
    have ed : S.u s (S.Cp d x3) = I.σ (S.u s x2) := by
      rw [I.Cp_σ, S.Cp_add, show -1 * d + d = 0 by ring, S.Cp_zero, I.u_σ]
    -- the label of the reversed edge `(i', i)`, with multiplier `-m`
    have hmsq : IsSquare (-m) := by
      obtain ⟨r, hr⟩ := hm; exact ⟨12 * r, by rw [hr]; ring_nf; rw [show (144 : ZMod 29) = -1 by decide]; ring⟩
    have hmn0 : -m ≠ 0 := neg_ne_zero.mpr hm0
    have hrev : p i - p i' = -m * d := by
      have : p i' - p i = m * d := hmd
      linear_combination -this
    have hlab' := hT i' i (Ne.symm hii') (-m) d hmsq hmn0 hd hrev
    have hc' : c + m * d = c' := by
      have : c' - c = m * d := hmd
      linear_combination -this
    have ha3 : ∀ j, S.a x3 j = S.a x (c' + -m * j) := by
      intro j; rw [I.a_σ, S.a_Cp, ha2, ← hc']; congr 1; ring
    have hm3 : S.maskL (S.u s x3) = maskP (fun j => e (c' + -m * j)) 0 := by
      rw [S.maskL_u s hs1]; congr 1; funext j; unfold prof; rw [ha3]; rfl
    have hm3d : S.maskL (S.u s (S.Cp d x3)) = maskP (fun j => e (c' + -m * j)) d := by
      rw [S.maskL_u s hs1]; funext j; unfold maskP prof
      rw [S.a_Cp, S.a_Cp, ha3, ha3]
      simp only [e, prof]; congr 2 <;> ring_nf
    apply F.pairs x3 hx3 hq3 s hs1 d hd
    right; left
    refine ⟨?_, ?_, ?_⟩
    · rw [e0, I.N_σ, hNd]; exact hd'
    · rw [ed, I.N_σ, hN0]; exact h0
    · rw [hm3, hm3d]; exact hlab'
  · apply F.pairs x2 hx2 hq2 s hs1 d hd
    right; right
    refine ⟨by rw [hN0]; exact h0, by rw [hNd]; exact hd', ?_⟩
    rw [hmask0, hmaskd]; exact hlab

end Setting
end Audit.L15
