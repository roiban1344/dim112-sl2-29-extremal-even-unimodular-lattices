import Mathlib

/-!
# One deduction for `L112.01` and `L112.02`: gluing two lattices of rank 56 modulo 2

`L112.01` is `{(x, xτ + 2y)/√2}` with both components in `L₅₆`; `L112.02` is
`{(xY_A + vY_B)/2 : v ≡ xφ (mod 2B)}` with components in two different lattices `A`, `B`.
Both are the lattice `{(x, v)/√2 : x ∈ A, v ∈ B, v ≡ φ x (mod 2B)}` for an additive map
`φ : A → B` (for `L112.01`, `A = B = L₅₆` and `φ = τ`). This file proves the reduction of
"minimum 10" to four coset conditions once, for any such `A, B, φ`, and derives from it the
two cases used in the paper.

Lean writes maps on the left. `NA x = BA x x`, and the norm of the glued vector `(x, v)/√2`
is `(NA x + NB v)/2`, so "no vector of norm `≤ 8`" is `NA x + NB v ≥ 20` for `(x, v) ≠ 0`.
-/

namespace Audit.Glue2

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

/-- The gluing data: two lattices and an additive map `φ : A → B` that preserves norms
modulo 4 and is injective modulo 2. -/
structure Glue (A B : Type*) [AddCommGroup A] [AddCommGroup B] where
  LA : Lat A
  LB : Lat B
  φ : A →+ B
  par : ∀ x, (LB.N (φ x) - LA.N x) % 4 = 0
  inj2 : ∀ x, (∃ y, φ x = 2 • y) → ∃ a, x = 2 • a

namespace Glue
variable {A B : Type*} [AddCommGroup A] [AddCommGroup B] (G : Glue A B)

/-- The four coset conditions of `lem:glue2`, stated by norms, in the form used for `L112.02` (where the
reverse direction is a separate computation). -/
structure Cosets : Prop where
  c66  : ∀ r : A, G.LA.N r = 6 → ∀ y : B, G.LB.N (G.φ r + 2 • y) ≠ 6
  c610 : ∀ r : A, G.LA.N r = 6 → ∀ y : B, G.LB.N (G.φ r + 2 • y) ≠ 10
  c106 : ∀ r : A, G.LA.N r = 10 → ∀ y : B, G.LB.N (G.φ r + 2 • y) ≠ 6
  c88  : ∀ r : A, G.LA.N r = 8 → ∀ y : B, G.LB.N (G.φ r + 2 • y) ≠ 8

/-- **`lem:glue2`** in the parity form (for `L112.01`) and **`prop:l02`** (for `L112.02`):
the glued lattice has no nonzero vector of norm `≤ 8`. -/
theorem no_short (hc : G.Cosets) (x : A) (y : B) (hne : x ≠ 0 ∨ G.φ x + 2 • y ≠ 0) :
    20 ≤ G.LA.N x + G.LB.N (G.φ x + 2 • y) := by
  set v := G.φ x + 2 • y with hv
  have hA := G.LA.N_nonneg x
  have hB := G.LB.N_nonneg v
  by_cases hx : x = 0
  · -- `x = 0`: `v = 2y`, `y ≠ 0`
    subst hx
    have hy : y ≠ 0 := by
      rintro rfl; simp [hv] at hne
    have : v = 2 • y := by simp [hv]
    have := G.LB.N_two_ge y hy
    rw [‹v = 2 • y›]; omega
  by_cases hv0 : v = 0
  · -- `v = 0`: `φ x ∈ 2B`, hence `x ∈ 2A`
    obtain ⟨a, ha⟩ := G.inj2 x ⟨-y, by
      have : G.φ x = -(2 • y) := eq_neg_of_add_eq_zero_left hv0.symm.symm
      rw [this, smul_neg]⟩
    have ha0 : a ≠ 0 := by rintro rfl; simp at ha; exact hx ha
    have := G.LA.N_two_ge a ha0
    rw [ha]; omega
  have h6A := G.LA.min6 x hx
  have h6B := G.LB.min6 v hv0
  have heA := G.LA.N_even x
  have heB := G.LB.N_even v
  have hmod : (G.LB.N v - G.LA.N x) % 4 = 0 := by
    have h1 := G.par x
    have h2 : G.LB.N v = G.LB.N (G.φ x) + 4 * G.LB.B (G.φ x) y + 4 * G.LB.N y := by
      rw [hv]; exact G.LB.N_add_two _ _
    unfold Lat.N at *; omega
  by_contra hlt
  push Not at hlt
  unfold Lat.N at *
  -- the only pairs of even norms `≥ 6` with sum `≡ 0 (mod 4)` and `≤ 16`
  have hcases : (G.LA.B x x = 6 ∧ G.LB.B v v = 6) ∨ (G.LA.B x x = 6 ∧ G.LB.B v v = 10) ∨
      (G.LA.B x x = 10 ∧ G.LB.B v v = 6) ∨ (G.LA.B x x = 8 ∧ G.LB.B v v = 8) := by omega
  rcases hcases with ⟨h1, h2⟩ | ⟨h1, h2⟩ | ⟨h1, h2⟩ | ⟨h1, h2⟩
  · exact hc.c66 x h1 y h2
  · exact hc.c610 x h1 y h2
  · exact hc.c106 x h1 y h2
  · exact hc.c88 x h1 y h2

/-- The three class conditions of `lem:glue2`, with no parity hypothesis: (a) the partner class of
a vector of norm 6 has minimum `> 10`, (b) that of a vector of norm 8 has minimum `> 8`, (c) the
same as (a) from `B` to `A`. -/
structure Classes : Prop where
  a : ∀ x : A, G.LA.N x = 6 → ∀ y : B, 10 < G.LB.N (G.φ x + 2 • y)
  b : ∀ x : A, G.LA.N x = 8 → ∀ y : B, 8 < G.LB.N (G.φ x + 2 • y)
  c : ∀ x : A, ∀ y : B, G.LB.N (G.φ x + 2 • y) = 6 → 10 < G.LA.N x

/-- **`lem:glue2`**: under (a), (b), (c) the glued lattice has no nonzero vector of norm `≤ 8`.
Only `min = 6`, evenness and injectivity modulo 2 are used; `par` is not. -/
theorem no_short_classes (hc : G.Classes) (x : A) (y : B) (hne : x ≠ 0 ∨ G.φ x + 2 • y ≠ 0) :
    16 < G.LA.N x + G.LB.N (G.φ x + 2 • y) := by
  set v := G.φ x + 2 • y with hv
  have hA := G.LA.N_nonneg x
  have hB := G.LB.N_nonneg v
  by_cases hx : x = 0
  · subst hx
    have hy : y ≠ 0 := by
      rintro rfl; simp [hv] at hne
    have : v = 2 • y := by simp [hv]
    have := G.LB.N_two_ge y hy
    rw [‹v = 2 • y›]; omega
  by_cases hv0 : v = 0
  · obtain ⟨a, ha⟩ := G.inj2 x ⟨-y, by
      have : G.φ x = -(2 • y) := eq_neg_of_add_eq_zero_left hv0.symm.symm
      rw [this, smul_neg]⟩
    have ha0 : a ≠ 0 := by rintro rfl; simp at ha; exact hx ha
    have := G.LA.N_two_ge a ha0
    rw [ha]; omega
  have h6A := G.LA.min6 x hx
  have h6B := G.LB.min6 v hv0
  have heA := G.LA.N_even x
  have heB := G.LB.N_even v
  by_contra hlt
  push Not at hlt
  have ha' : G.LA.N x = 6 → 10 < G.LB.N v := fun h => hc.a x h y
  have hb' : G.LA.N x = 8 → 8 < G.LB.N v := fun h => hc.b x h y
  have hc' : G.LB.N v = 6 → 10 < G.LA.N x := hc.c x y
  unfold Lat.N at *
  omega

/-! ## The case `A = B`, `φ = τ` with `τ² = -5`: the reverse condition is free (`ssec:l01-tau`) -/

/-- If `φ` is an endomorphism of `A = B` with `φ (φ x) = -5x`, then the coset of `φ r` contains
`v` exactly when the coset of `φ v` contains `r`; so the condition `(10,6)` follows from `(6,10)`. -/
theorem c106_of_c610 (G : Glue A A) (hsq : ∀ x, G.φ (G.φ x) = -(5 • x))
    (h610 : ∀ r : A, G.LA.N r = 6 → ∀ y : A, G.LB.N (G.φ r + 2 • y) ≠ 10)
    (hsame : ∀ x, G.LA.N x = G.LB.N x) :
    ∀ r : A, G.LA.N r = 10 → ∀ y : A, G.LB.N (G.φ r + 2 • y) ≠ 6 := by
  intro r hr y hy
  -- `v = φ r + 2y` has norm 6, and `r = φ v + 2(3r - φ y)`
  set v := G.φ r + 2 • y
  have key : r = G.φ v + 2 • (3 • r - G.φ y) := by
    simp only [v, map_add, map_nsmul, hsq, smul_sub]
    abel_nf
  apply h610 v (by rw [hsame]; exact hy) (3 • r - G.φ y)
  rw [← key, ← hsame]; exact hr

/-- For `L112.01` condition (c) of `lem:glue2` follows from (a): with `A = B` and `τ² = -5`,
`x = τ v + 2(3x - τ y)` when `v = τ x + 2y`. -/
theorem c_of_a (G : Glue A A) (hsq : ∀ x, G.φ (G.φ x) = -(5 • x))
    (ha : ∀ x : A, G.LA.N x = 6 → ∀ y : A, 10 < G.LB.N (G.φ x + 2 • y))
    (hsame : ∀ x, G.LA.N x = G.LB.N x) :
    ∀ x : A, ∀ y : A, G.LB.N (G.φ x + 2 • y) = 6 → 10 < G.LA.N x := by
  intro r y hy
  set v := G.φ r + 2 • y
  have key : r = G.φ v + 2 • (3 • r - G.φ y) := by
    simp only [v, map_add, map_nsmul, hsq, smul_sub]
    abel_nf
  have := ha v (by rw [hsame]; exact hy) (3 • r - G.φ y)
  rw [← key, ← hsame] at this; exact this

/-! ## Reduction to orbit representatives (`ssec:l01-symmetry`, and the order-3 symmetry of `L112.02`) -/

/-- A compatible pair of isometries: `gA` of `A`, `gB` of `B`, with `φ ∘ gA ≡ gB ∘ φ (mod 2B)`.
For `L112.01` these are `(g, g)`, `g ∈ S`; for `L112.02`, `(g c_A^k, g c_B^k)`. -/
structure Compat where
  gA : A ≃+ A
  gB : B ≃+ B
  isoA : ∀ x, G.LA.N (gA x) = G.LA.N x
  isoB : ∀ x, G.LB.N (gB x) = G.LB.N x
  comm2 : ∀ x, ∃ z, G.φ (gA x) = gB (G.φ x) + 2 • z

/-- A property of the norms in the coset of `φ r` moves to the coset of `φ (gA r)`. -/
theorem transport (g : G.Compat) (P : ℤ → Prop) (r : A)
    (h : ∀ y, P (G.LB.N (G.φ r + 2 • y))) : ∀ y, P (G.LB.N (G.φ (g.gA r) + 2 • y)) := by
  intro y
  obtain ⟨z, hz⟩ := g.comm2 r
  have : G.φ (g.gA r) + 2 • y = g.gB (G.φ r + 2 • (g.gB.symm (z + y))) := by
    rw [hz, map_add, map_nsmul, AddEquiv.apply_symm_apply, smul_add]; abel
  rw [this, g.isoB]; exact h _

/-- The computed facts, as in the paper: every vector of norm 6 and 8 of `A` is the image of a
listed representative under a listed compatible pair, and the cosets of the representatives
satisfy the conditions. -/
structure Data where
  Sym : Set G.Compat
  reps6 : Set A
  reps8 : Set A
  reps10 : Set A
  cover6 : ∀ r, G.LA.N r = 6 → ∃ g ∈ Sym, ∃ r₀ ∈ reps6, r = g.gA r₀
  cover8 : ∀ r, G.LA.N r = 8 → ∃ g ∈ Sym, ∃ r₀ ∈ reps8, r = g.gA r₀
  cover10 : ∀ r, G.LA.N r = 10 → ∃ g ∈ Sym, ∃ r₀ ∈ reps10, r = g.gA r₀
  b6 : ∀ r ∈ reps6, ∀ y, G.LB.N (G.φ r + 2 • y) ≠ 6 ∧ G.LB.N (G.φ r + 2 • y) ≠ 10
  b8 : ∀ r ∈ reps8, ∀ y, G.LB.N (G.φ r + 2 • y) ≠ 8
  b10 : ∀ r ∈ reps10, ∀ y, G.LB.N (G.φ r + 2 • y) ≠ 6

theorem cosets_of_data (D : G.Data) : G.Cosets where
  c66 r hr y := by
    obtain ⟨g, -, r₀, hr₀, rfl⟩ := D.cover6 r hr
    exact (G.transport g (fun n => n ≠ 6 ∧ n ≠ 10) r₀ (D.b6 r₀ hr₀) y).1
  c610 r hr y := by
    obtain ⟨g, -, r₀, hr₀, rfl⟩ := D.cover6 r hr
    exact (G.transport g (fun n => n ≠ 6 ∧ n ≠ 10) r₀ (D.b6 r₀ hr₀) y).2
  c106 r hr y := by
    obtain ⟨g, -, r₀, hr₀, rfl⟩ := D.cover10 r hr
    exact G.transport g (fun n => n ≠ 6) r₀ (D.b10 r₀ hr₀) y
  c88 r hr y := by
    obtain ⟨g, -, r₀, hr₀, rfl⟩ := D.cover8 r hr
    exact G.transport g (fun n => n ≠ 8) r₀ (D.b8 r₀ hr₀) y

/-- The main statement for both lattices. -/
theorem extremal_of_data (D : G.Data) (x : A) (y : B) (hne : x ≠ 0 ∨ G.φ x + 2 • y ≠ 0) :
    20 ≤ G.LA.N x + G.LB.N (G.φ x + 2 • y) :=
  G.no_short (G.cosets_of_data D) x y hne

/-! ## Certificates (`lem:midpoint`, `lem:odd-coset`, `lem:even-coset`), on the side `B` -/

/-- **Midpoint lemma.** -/
theorem midpoint (w w' z : B) (hz : w - w' = 2 • z) (hne : z ≠ 0) :
    24 ≤ G.LB.N w + G.LB.N w' - 2 * G.LB.B w w' := by
  have h := G.LB.N_two_ge z hne
  rw [← hz] at h
  have : G.LB.N (w - w') = G.LB.N w + G.LB.N w' - 2 * G.LB.B w w' := by
    rw [sub_eq_add_neg, G.LB.N_add, G.LB.N_neg]; unfold Lat.N
    simp [map_neg]; ring
  linarith

/-- A certificate `w₀` (norm `N₀ ∈ [12, 20]`, `|⟨w₀, u⟩| ≤ 6` for all `u` of norm 6) excludes
norms `6, 8, 10` from its coset. -/
theorem cert (w₀ : B) (hN : 12 ≤ G.LB.N w₀ ∧ G.LB.N w₀ ≤ 20)
    (hcert : ∀ u, G.LB.N u = 6 → G.LB.B w₀ u ≤ 6 ∧ -6 ≤ G.LB.B w₀ u)
    (z : B) : G.LB.N (w₀ + 2 • z) ≠ 6 ∧ G.LB.N (w₀ + 2 • z) ≠ 8 ∧
      G.LB.N (w₀ + 2 • z) ≠ 10 := by
  set w := w₀ + 2 • z
  by_contra hbad
  have hm : G.LB.N w = 6 ∨ G.LB.N w = 8 ∨ G.LB.N w = 10 := by tauto
  -- the midpoints `-z` and `w₀ + z`
  have hz0 : z ≠ 0 := by rintro rfl; simp [w] at hm; omega
  have hz1 : w₀ + z ≠ 0 := by
    intro h
    have : w = -w₀ := by
      have : z = -w₀ := eq_neg_of_add_eq_zero_right h
      simp only [w, this, smul_neg, two_nsmul]; abel
    rw [this, G.LB.N_neg] at hm; omega
  have e1 : G.LB.N w = G.LB.N w₀ + 4 * G.LB.B w₀ z + 4 * G.LB.N z := G.LB.N_add_two _ _
  have e2 : G.LB.N (w₀ + z) = G.LB.N w₀ + G.LB.N z + 2 * G.LB.B w₀ z := G.LB.N_add _ _
  have m1 := G.LB.min6 z hz0
  have m2 := G.LB.min6 _ hz1
  have ev1 := G.LB.N_even z
  have ev2 := G.LB.N_even (w₀ + z)
  unfold Lat.N at *
  -- `N(z) + N(w₀ + z) = (N w₀ + N w)/2 < 16`: one of the midpoints is a vector of norm 6
  have hsum : G.LB.B z z + G.LB.B (w₀ + z) (w₀ + z) < 16 := by omega
  have hone : G.LB.B z z = 6 ∨ G.LB.B (w₀ + z) (w₀ + z) = 6 := by omega
  rcases hone with h6 | h6
  · -- `u = -z` has norm 6 and `⟨w₀, u⟩ = (N₀ + 24 - m)/4 > 6`
    have hu : G.LB.N (-z) = 6 := by rw [G.LB.N_neg]; exact h6
    have := hcert (-z) hu
    simp [map_neg] at this
    omega
  · have := hcert (w₀ + z) h6
    simp only [map_add] at this
    have hs := G.LB.symm z w₀
    omega

end Glue
end Audit.Glue2
