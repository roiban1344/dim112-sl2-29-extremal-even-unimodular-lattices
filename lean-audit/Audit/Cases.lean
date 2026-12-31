import Mathlib

/-!
# The case analysis up to "at most fifteen"

`thm:twelve-types` lists twelve module types; `thm:three-types` excludes nine by name and keeps three.
This file checks that the nine plus the three are exactly the twelve, with nothing left out
and nothing counted twice, and checks the counting steps after that (`prop:wb2-orbits`, `prop:wb2-short`,
the introduction's `2 + 12 + 1`). The module types are computed from the table of `prop:irreducibles`,
as in `Audit/Arith.lean`; the decisions inside each case are not part of this file.
-/

namespace Audit.Cases

def irr : List (ℕ × ℕ × Bool) :=
  [(1,1,false), (28,0,false), (56,0,false), (112,0,false), (29,1,false), (30,2,false),
   (90,6,false), (90,6,false),
   (56,0,true), (56,0,true), (112,0,true), (224,0,true), (60,4,true), (360,24,true)]

/-- All multiplicity vectors with `∑ mᵢ dᵢ = n`. -/
def splits : List (ℕ × ℕ × Bool) → ℕ → List (List ℕ)
  | [], 0 => [[]]
  | [], _ + 1 => []
  | (d, _, _) :: rest, n =>
      (List.range (n / d + 1)).flatMap fun k =>
        (splits rest (n - k * d)).map (k :: ·)

def fixDim (m : List ℕ) : ℕ := (List.zipWith (fun k (x : ℕ × ℕ × Bool) => k * x.2.1) m irr).sum
def faithful (m : List ℕ) : Bool :=
  (List.zipWith (fun k (x : ℕ × ℕ × Bool) => decide (0 < k) && x.2.2) m irr).any id


/-- Indices into `irr`. -/
def R28 := 1
def P56 := 2
def P112 := 3
def Wa := 8
def Wb := 9
def U112 := 10

/-- A module type given by `(index, multiplicity)` pairs. -/
def mk (l : List (ℕ × ℕ)) : List ℕ :=
  (List.range 14).map fun i => ((l.filter (·.1 = i)).map (·.2)).sum

/-- The nine types excluded in `thm:three-types`, in the order written there. -/
def excluded : List (List ℕ) :=
  [mk [(Wa,1),(P56,1)], mk [(Wa,1),(R28,2)], mk [(Wb,1),(P56,1)], mk [(R28,2),(P56,1)],
   mk [(Wa,1),(Wb,1)], mk [(R28,4)], mk [(P56,2)], mk [(Wb,1),(R28,2)], mk [(P112,1)]]

/-- The three types kept: `W_a²`, `W_b²`, `U₁₁₂`. -/
def kept : List (List ℕ) := [mk [(Wa,2)], mk [(Wb,2)], mk [(U112,1)]]

/-- The types of `thm:twelve-types`: total dimension 112 and no fixed vector of an element of order 29. -/
def twelve : List (List ℕ) := (splits irr 112).filter (fun m => fixDim m = 0)

/-- **`thm:twelve-types` + `thm:three-types`.** The nine excluded and the three kept types are twelve distinct
types, and they are exactly the types of `thm:twelve-types`. The three kept types are faithful
(`-1` acts as `-1`), as `thm:three-types` says. -/
theorem nine_plus_three :
    (excluded ++ kept).Nodup ∧ (excluded ++ kept).length = 12 ∧
    (∀ m, m ∈ twelve ↔ m ∈ excluded ++ kept) ∧ kept.all faithful = true := by
  refine ⟨by decide, by decide, fun m => ?_, by decide⟩
  have : twelve.Perm (excluded ++ kept) := by decide
  exact this.mem_iff

/-- **`prop:wb2-orbits`.** `(q² + 1)(q + 1)` Lagrangian planes for `q = 29`, and the orbit table adds
up to it, with 231 orbits. -/
theorem wb2_orbits :
    (29 ^ 2 + 1) * (29 + 1) = 25260 ∧
    2 * 9 + 1 * 12 + 1 * 18 + 2 * 24 + 19 * 36 + 72 * 72 + 134 * 144 = 25260 ∧
    2 + 1 + 1 + 2 + 19 + 72 + 134 = 231 := by decide

/-- The 18 classes of `prop:wb2-short`(2) as listed. -/
def surv : List ℕ := [20, 21, 42, 52, 54, 63, 66, 83, 104, 127, 133, 137, 139, 176, 189, 193, 196, 203]
def pairs : List (ℕ × ℕ) := [(20,54), (42,133), (63,193), (66,203), (137,189), (139,196)]
def singles : List ℕ := [21, 52, 83, 104, 127, 176]
/-- The representatives named `L112.03`, …, `L112.14`. -/
def reps : List ℕ := [63, 66, 137, 139, 21, 52, 83, 104, 127, 176, 20, 42]

/-- **`prop:wb2-short`.** `213 + 18 = 231`; the six pairs and six singles partition the 18 classes;
the twelve representatives are one from each pair and all singles, so at most 12 lattices. -/
theorem wb2_disposition :
    213 + surv.length = 231 ∧ surv.Nodup ∧
    (pairs.flatMap (fun p => [p.1, p.2]) ++ singles).Perm surv ∧
    reps.Nodup ∧ reps.length = 12 ∧
    (∀ p ∈ pairs, (p.1 ∈ reps ∨ p.2 ∈ reps) ∧ ¬ (p.1 ∈ reps ∧ p.2 ∈ reps)) ∧
    (∀ s ∈ singles, s ∈ reps) ∧ (∀ r ∈ reps, r ∈ surv) := by decide

/-- **A04, A06, A07.** Type `W_a²`: of the 8 classes of the genus, classes 3, 4, 5 have a vector
of norm 8 and classes 0, 2, 6 one of norm 6; classes 1 and 7 remain. -/
theorem wa2_disposition :
    ([3, 4, 5] ++ [0, 2, 6] ++ [1, 7]).Perm (List.range 8) := by decide

/-- **U10–U13.** Type `U₁₁₂`: of 92 candidates, 64 have a vector of norm 8 in a fixed
sublattice; the other 28 form 14 isometric pairs, and 13 of the pairs have a vector of norm 8
on one (hence both) members; one pair, `{18, 41}`, remains. -/
theorem u112_disposition :
    92 - 64 = 28 ∧ 28 = 2 * 14 ∧ 64 + 2 * 13 = 90 ∧ 92 - 90 = 2 ∧ 14 - 13 = 1 := by decide

/-- The introduction: `2 + 12 + 1 = 15`. -/
theorem total : 2 + reps.length + 1 = 15 := by decide

end Audit.Cases

#print axioms Audit.Cases.nine_plus_three
#print axioms Audit.Cases.wb2_disposition
