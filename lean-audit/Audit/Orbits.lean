import Mathlib

/-!
# Orbit completeness for the norm-6 and norm-8 cosets (`L112.01`, `L112.02`)

The paper lists coset representatives as unions of orbits and concludes that the list is
complete because the orbit sizes add up to the number of cosets. Two facts are used:

* **Part A.** A finite family of pairwise disjoint subsets of a finite set `X`, whose sizes add
  up to `|X|`, covers `X`.
* **Part B.** In an even lattice of minimum `≥ 6`, two vectors of the same norm `m ≤ 8` in the
  same coset of `2L` are equal up to sign. So a coset of `2L` of norm 6 or 8 holds exactly one
  pair `±x`, and counting cosets is counting pairs.
-/

namespace Audit.Orbits

open Finset

/-- **Part A.** Disjoint pieces of `X` whose sizes add up to `|X|` cover `X`. -/
theorem cover_of_card_sum {α ι : Type*} [DecidableEq α] (X : Finset α) (I : Finset ι)
    (O : ι → Finset α) (hsub : ∀ i ∈ I, O i ⊆ X)
    (hdisj : (I : Set ι).PairwiseDisjoint O)
    (hsum : ∑ i ∈ I, (O i).card = X.card) :
    I.biUnion O = X := by
  apply eq_of_subset_of_card_le
  · exact biUnion_subset.2 hsub
  · rw [card_biUnion hdisj, hsum]

namespace Glue2
/-- A lattice with an integral symmetric bilinear form, even, of minimum at least 6. -/
structure Lat (L : Type*) [AddCommGroup L] where
  B : L →+ L →+ ℤ
  symm : ∀ x y, B x y = B y x
  even : ∀ x, B x x % 2 = 0
  min6 : ∀ x, x ≠ 0 → 6 ≤ B x x

namespace Lat
variable {L : Type*} [AddCommGroup L] (S : Lat L)

def N (x : L) : ℤ := S.B x x

theorem N_add (a b : L) : S.N (a + b) = S.N a + S.N b + 2 * S.B a b := by
  unfold N; simp only [map_add, AddMonoidHom.add_apply]; rw [S.symm b a]; ring

theorem N_neg (a : L) : S.N (-a) = S.N a := by
  unfold N; simp

theorem N_two (y : L) : S.N (2 • y) = 4 * S.N y := by
  rw [two_nsmul, N_add]; unfold N; ring

theorem B_two (a y : L) : S.B a (2 • y) = 2 * S.B a y := by
  rw [two_nsmul, map_add]; ring

theorem N_add_two (a y : L) : S.N (a + 2 • y) = S.N a + 4 * S.B a y + 4 * S.N y := by
  rw [N_add, N_two, B_two]; ring

theorem N_nonneg (x : L) : 0 ≤ S.N x := by
  by_cases h : x = 0
  · subst h; simp [N]
  · have := S.min6 x h; unfold N; omega

theorem N_even (x : L) : S.N x % 2 = 0 := S.even x

/-- Two vectors of norm `≥ 24` lie in `2L ∖ {0}`. -/
theorem N_two_ge (y : L) (hy : y ≠ 0) : 24 ≤ S.N (2 • y) := by
  rw [N_two]; have := S.min6 y hy; unfold N at *; omega

end Lat
end Glue2
open Glue2

variable {L : Type*} [AddCommGroup L] (S : Lat L)

theorem parallelogram (a b : L) : S.N (a - b) + S.N (a + b) = 2 * S.N a + 2 * S.N b := by
  have h1 := S.N_add a b
  have h2 := S.N_add a (-b)
  rw [S.N_neg] at h2
  have h3 : S.B a (-b) = - S.B a b := by simp
  rw [sub_eq_add_neg]; rw [h3] at h2; linarith

/-- **Part B.** Same norm `m ≤ 11`, same coset of `2L` ⇒ equal up to sign. -/
theorem eq_or_eq_neg (x y z : L) (m : ℤ) (hx : S.N x = m) (hy : S.N y = m) (hm : m ≤ 11)
    (hz : x - y = 2 • z) : y = x ∨ y = -x := by
  have hp := parallelogram S x y
  have hxy : x + y = 2 • (x - z) := by
    rw [smul_sub, ← hz]; abel
  by_cases h0 : z = 0
  · left; subst h0; simp at hz; exact (sub_eq_zero.1 hz).symm
  by_cases h1 : x - z = 0
  · right
    have : x + y = 0 := by rw [hxy, h1, smul_zero]
    exact eq_neg_of_add_eq_zero_right this
  have a := S.N_two_ge z h0
  have b := S.N_two_ge (x - z) h1
  rw [hz, hxy] at hp
  omega

/-- The case used in the paper: norms 6 and 8. -/
theorem coset_pair (x y z : L) (m : ℤ) (hm : m = 6 ∨ m = 8) (hx : S.N x = m) (hy : S.N y = m)
    (hz : x - y = 2 • z) : y = x ∨ y = -x :=
  eq_or_eq_neg S x y z m hx hy (by omega) hz

end Audit.Orbits

#print axioms Audit.Orbits.cover_of_card_sum
#print axioms Audit.Orbits.coset_pair
