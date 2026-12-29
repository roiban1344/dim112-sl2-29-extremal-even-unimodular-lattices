/-
# Extremality of the twelve lattices of type W_b²: the reduction lemma and correctness of the decision procedure

States the reduction (Lemma 5.7 of `proof/ch5-wb2.typ`) with the computational facts as named
hypotheses. Does not import Mathlib (no sets and no groups are used; only "functions" and
"integer inequalities" are needed).

## How to read this file
Write the elements of the 112-dimensional lattice `L ⊂ ι(B₀ ⊕ B₀)` as `(x, y)` (`x, y ∈ B₀`).
The norm is `(b x + b y) / 29` and `L` is even, so
"no nonzero element of norm ≤ 8" ⇔ "no nonzero `(x, y) ∈ L` with `b x + b y ≤ 232`".
Here `232 = 2h` (`h = 116`).

- `cls : B → C` is `B₀ → B₀/M'` (`C = 𝔽₂₉⁸`); `cls x = 0` ⇔ `x ∈ M'`. Additivity is not used.
- `inT c`, `tm c` are the table `T₁₁₆` (class → the minimum of `b` on that class). `rep c` means
  that `c` is a representative of an `SL₂(29)` orbit of the table.
- `act g`, `cact g` are the actions of an element `g` of `SL₂(29)` on `B₀` and on `C`. The group
  axioms are not used (only the three compatibilities below are).

## Hypotheses and the computations that checked them (`certificates/Wb2/`)
| hypothesis | content | computation |
|---|---|---|
| `b_even`, `b_zero` | `b` is even integer-valued, `b 0 = 0` | the diagonal of the Gram matrix is even (integer arithmetic) |
| `act_b`, `act_cls`, `act_L` | the action preserves `b`, is compatible with the classes, and preserves `L` | integer arithmetic on the generators (asserts in `2026-10-22-sl29-verify-a.py prep` (`certificates/Wb2/enum/`) and `decide`) |
| `hM` | nonzero elements of `M'` have `b > 232` | `enum N … 232` (hit = −1), floating-point lemma (Lemma A.2 of `proof/appendix-enumeration.typ`) |
| `T_complete`, `T_lower`, `T_ne` | the table contains the class of every element with `b ≤ 116`, `tm` is a lower bound on the class, class 0 is absent | `enum T` (complete enumeration) + `merge`, floating-point lemma |
| `T_orbit`, `rep_inT` | every nonzero class of the table is moved to a representative | `merge` (orbits by union-find) |
| `case_i₁`, `case_i₂` | the nonzero classes of `Γ ∩ (0 ⊕ V)`, `Γ ∩ (V ⊕ 0)` have no point with `b ≤ 232` | `decide` (for the twelve, both have dimension 0) |
| `tab₁`, `tab₂` | for a representative paired with a partner in the table, the sum of the `tm` exceeds 232 | `decide` (table lookup) |
| `cvp₁`, `cvp₂` | for a representative paired with a partner not in the table, some class in the partner's orbit has no point inside radius `232 − tm` | `decide` + `enum C`, floating-point lemma |
(`₂` is the version with the two sides swapped.)

Conclusion `no_short`: there is no nonzero `(x, y) ∈ L` with `b x + b y ≤ 232`.
-/

namespace EEUL.SL29

section
variable {B C G : Type} [Zero B] [Zero C]

/-- The one-sided version (the smaller side on the left). `no_short` uses it once for each side. -/
theorem side
    (b : B → Int) (cls : B → C) (L : B → B → Prop) (inT : C → Prop) (tm : C → Int) (rep : C → Prop)
    (act : G → B → B) (cact : G → C → C) (h : Int)
    (h_nonneg : 0 ≤ h) (h_even : ∃ k, h = 2 * k)
    (b_zero : b 0 = 0) (b_even : ∀ x, ∃ k, b x = 2 * k)
    (act_b : ∀ g x, b (act g x) = b x)
    (act_cls : ∀ g x, cls (act g x) = cact g (cls x))
    (act_L : ∀ g x y, L x y → L (act g x) (act g y))
    (hM : ∀ x, cls x = 0 → x ≠ 0 → 2 * h < b x)
    (T_complete : ∀ x, cls x ≠ 0 → b x ≤ h → inT (cls x))
    (T_lower : ∀ x, inT (cls x) → tm (cls x) ≤ b x)
    (T_ne : ¬ inT 0)
    (T_orbit : ∀ c, inT c → ∃ g, rep (cact g c))
    (rep_inT : ∀ c, rep c → inT c)
    (case_i₁ : ∀ x y, L x y → cls x = 0 → cls y ≠ 0 → 2 * h < b y)
    (case_i₂ : ∀ x y, L x y → cls y = 0 → cls x ≠ 0 → 2 * h < b x)
    (tab₁ : ∀ x y, L x y → rep (cls x) → inT (cls y) → 2 * h < tm (cls x) + tm (cls y))
    (cvp₁ : ∀ x y, L x y → rep (cls x) → cls y ≠ 0 → ¬ inT (cls y) → h + 2 ≤ 2 * h - tm (cls x) →
      ∃ g, ∀ z, cls z = cact g (cls y) → 2 * h - tm (cls x) < b z)
    (x y : B) (hxy : L x y) (hne : ¬ (x = 0 ∧ y = 0)) (hle : b x ≤ b y) :
    2 * h < b x + b y := by
  apply Int.lt_of_not_ge
  intro hsum
  have hx : b x ≤ h := by omega
  by_cases hcx : cls x = 0
  · -- x ∈ M'
    by_cases hx0 : x = 0
    · subst hx0
      rw [b_zero] at hsum
      by_cases hcy : cls y = 0
      · have hy0 : y ≠ 0 := fun hy => hne ⟨rfl, hy⟩
        have := hM y hcy hy0; omega
      · have := case_i₁ 0 y hxy hcx hcy; omega
    · have := hM x hcx hx0; omega
  · -- x ∉ M': it is in the table; move it to the orbit representative
    have hTx : inT (cls x) := T_complete x hcx hx
    obtain ⟨g, hg⟩ := T_orbit (cls x) hTx
    have hrep : rep (cls (act g x)) := by rw [act_cls]; exact hg
    have hL' : L (act g x) (act g y) := act_L g x y hxy
    have hbx : b (act g x) = b x := act_b g x
    have hby : b (act g y) = b y := act_b g y
    have htx : tm (cls (act g x)) ≤ b x := hbx ▸ T_lower _ (rep_inT _ hrep)
    have hcx' : cls (act g x) ≠ 0 := fun h0 => T_ne (h0 ▸ rep_inT _ hrep)
    by_cases hcy' : cls (act g y) = 0
    · -- the partner is 0: Γ ∩ (V ⊕ 0)
      have := case_i₂ _ _ hL' hcy' hcx'; omega
    · by_cases hTy : inT (cls (act g y))
      · -- the partner is in the table
        have h1 := tab₁ _ _ hL' hrep hTy
        have h2 : tm (cls (act g y)) ≤ b y := hby ▸ T_lower _ hTy
        omega
      · -- the partner is not in the table: b y ≥ h + 2; closest-vector check
        have hy1 : h < b y := by
          apply Int.lt_of_not_ge; intro hy
          exact hTy (T_complete _ hcy' (by omega))
        obtain ⟨k, hk⟩ := b_even y
        obtain ⟨j, hj⟩ := h_even
        have hy2 : h + 2 ≤ b y := by omega
        obtain ⟨g', hg'⟩ := cvp₁ _ _ hL' hrep hcy' hTy (by omega)
        have := hg' (act g' (act g y)) (act_cls g' _)
        rw [act_b, hby] at this
        omega

/-- **Correctness of the decision procedure** (the reduction). If all hypotheses hold, there is no
nonzero `(x, y) ∈ L` with `b x + b y ≤ 2h`.
For `h = 116`, the norm on `L` is `(b x + b y)/29`, so this says "the minimum is at least 10"
(the lattice is even, so a norm greater than 8 is at least 10). -/
theorem no_short
    (b : B → Int) (cls : B → C) (L : B → B → Prop) (inT : C → Prop) (tm : C → Int) (rep : C → Prop)
    (act : G → B → B) (cact : G → C → C) (h : Int)
    (h_nonneg : 0 ≤ h) (h_even : ∃ k, h = 2 * k)
    (b_zero : b 0 = 0) (b_even : ∀ x, ∃ k, b x = 2 * k)
    (act_b : ∀ g x, b (act g x) = b x)
    (act_cls : ∀ g x, cls (act g x) = cact g (cls x))
    (act_L : ∀ g x y, L x y → L (act g x) (act g y))
    (hM : ∀ x, cls x = 0 → x ≠ 0 → 2 * h < b x)
    (T_complete : ∀ x, cls x ≠ 0 → b x ≤ h → inT (cls x))
    (T_lower : ∀ x, inT (cls x) → tm (cls x) ≤ b x)
    (T_ne : ¬ inT 0)
    (T_orbit : ∀ c, inT c → ∃ g, rep (cact g c))
    (rep_inT : ∀ c, rep c → inT c)
    (case_i₁ : ∀ x y, L x y → cls x = 0 → cls y ≠ 0 → 2 * h < b y)
    (case_i₂ : ∀ x y, L x y → cls y = 0 → cls x ≠ 0 → 2 * h < b x)
    (tab₁ : ∀ x y, L x y → rep (cls x) → inT (cls y) → 2 * h < tm (cls x) + tm (cls y))
    (tab₂ : ∀ x y, L x y → rep (cls y) → inT (cls x) → 2 * h < tm (cls y) + tm (cls x))
    (cvp₁ : ∀ x y, L x y → rep (cls x) → cls y ≠ 0 → ¬ inT (cls y) → h + 2 ≤ 2 * h - tm (cls x) →
      ∃ g, ∀ z, cls z = cact g (cls y) → 2 * h - tm (cls x) < b z)
    (cvp₂ : ∀ x y, L x y → rep (cls y) → cls x ≠ 0 → ¬ inT (cls x) → h + 2 ≤ 2 * h - tm (cls y) →
      ∃ g, ∀ z, cls z = cact g (cls x) → 2 * h - tm (cls y) < b z)
    (x y : B) (hxy : L x y) (hne : ¬ (x = 0 ∧ y = 0)) :
    2 * h < b x + b y := by
  by_cases hle : b x ≤ b y
  · exact side b cls L inT tm rep act cact h h_nonneg h_even b_zero b_even act_b act_cls act_L hM
      T_complete T_lower T_ne T_orbit rep_inT case_i₁ case_i₂ tab₁ cvp₁ x y hxy hne hle
  · -- apply the one-sided version to the lattice with the sides swapped
    have := side b cls (fun u v => L v u) inT tm rep act cact h h_nonneg h_even b_zero b_even act_b act_cls
      (fun g u v huv => act_L g v u huv) hM T_complete T_lower T_ne T_orbit rep_inT
      (fun u v huv h1 h2 => case_i₂ v u huv h1 h2) (fun u v huv h1 h2 => case_i₁ v u huv h1 h2)
      (fun u v huv h1 h2 => tab₂ v u huv h1 h2) (fun u v huv h1 h2 h3 h4 => cvp₂ v u huv h1 h2 h3 h4)
      y x hxy (fun ⟨h1, h2⟩ => hne ⟨h2, h1⟩) (by omega)
    omega

end

end EEUL.SL29
