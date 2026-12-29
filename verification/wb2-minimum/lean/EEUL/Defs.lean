/-
# Definitions: lattices given by Gram matrices

This file contains **definitions only** (no proofs). The theorems of this project are stated
using only these definitions and Mathlib's. So a reader who wants to check "what exactly was
proved" needs to trust only this file (together with the theorem statements themselves).

Conventions:
* A lattice is given by its Gram matrix `G` (the table of inner products of the basis vectors,
  with integer entries). A lattice point is given by its coordinates `x : Fin n → ℤ` (a tuple of
  n integers) with respect to the basis.
* The norm is the squared length `(x, x) = xᵀ G x`.
-/
import Mathlib

namespace EEUL

open Matrix

variable {n : ℕ}

/-- A Gram matrix of rank `n`. The entry `G i j` is the inner product `(bᵢ, bⱼ)` of the basis
vectors `bᵢ, bⱼ`. That the entries are integers (= the lattice is integral) is built into the type. -/
abbrev Gram (n : ℕ) := Matrix (Fin n) (Fin n) ℤ

/-- The inner product `(x, y) = xᵀ G y = Σᵢ Σⱼ xᵢ Gᵢⱼ yⱼ`, where `x, y` are coordinates with
respect to the basis. -/
def form (G : Gram n) (x y : Fin n → ℤ) : ℤ := x ⬝ᵥ (G *ᵥ y)

/-- The norm `(x, x)` (squared length). -/
def qnorm (G : Gram n) (x : Fin n → ℤ) : ℤ := form G x x

/-- `G` is the Gram matrix of a (positive definite) lattice:
it is symmetric, and `(x, x) > 0` for every nonzero integer vector `x`. -/
structure IsLattice (G : Gram n) : Prop where
  /-- Symmetry `(bᵢ, bⱼ) = (bⱼ, bᵢ)`. -/
  symm : ∀ i j, G i j = G j i
  /-- Positive definiteness: `(x, x) > 0` whenever `x ≠ 0`. -/
  pos : ∀ x : Fin n → ℤ, x ≠ 0 → 0 < qnorm G x

/-- **Even lattice**: every point has even norm `(x, x)`. -/
def IsEven (G : Gram n) : Prop := ∀ x : Fin n → ℤ, Even (qnorm G x)

/-- **Unimodular**: the lattice equals its dual lattice (`L = L^#`).

In coordinates: every additive map `φ : ℤⁿ → ℤ` from the lattice to the integers is represented
as `φ(x) = (x, y)` by exactly one lattice point `y`.
(`L^#` is the set of vectors having integer inner product with every point of `L`, and its
elements correspond one-to-one to the maps `φ`. Since `L ⊆ L^#` always holds for an integral
lattice, the content is the part "every `φ` comes from a point of `L`".) -/
def IsUnimodular (G : Gram n) : Prop :=
  ∀ φ : (Fin n → ℤ) →+ ℤ, ∃! y : Fin n → ℤ, ∀ x, φ x = form G x y

/-- **Even unimodular lattice**. -/
structure IsEvenUnimodular (G : Gram n) : Prop where
  lattice : IsLattice G
  even : IsEven G
  unimodular : IsUnimodular G

/-- The **minimum** (minimal norm) is `m`:
there is a nonzero point of norm `m`, and every nonzero point has norm at least `m`. -/
def IsMinNorm (G : Gram n) (m : ℤ) : Prop :=
  (∃ x : Fin n → ℤ, x ≠ 0 ∧ qnorm G x = m) ∧ ∀ x : Fin n → ℤ, x ≠ 0 → m ≤ qnorm G x

/-- The upper bound `2⌊n/24⌋ + 2` on the minimum of an even unimodular lattice of rank `n`
(Mallows–Odlyzko–Sloane). `n / 24` is natural-number division (rounding down). -/
def extremalMin (n : ℕ) : ℤ := 2 * ((n / 24 : ℕ) : ℤ) + 2

/-- **Extremal even unimodular lattice** (EEUL):
even unimodular, with minimum exactly `2⌊n/24⌋ + 2`. -/
def IsExtremal (G : Gram n) : Prop :=
  IsEvenUnimodular G ∧ IsMinNorm G (extremalMin n)

/-- The set of points of norm exactly `m`. When `m` is the minimum, its cardinality is the
**kissing number**. -/
def vectorsOfNorm (G : Gram n) (m : ℤ) : Set (Fin n → ℤ) := {x | qnorm G x = m}

/-! ## Theta series and modular forms -/

open UpperHalfPlane PowerSeries
open scoped MatrixGroups

/-- **The property "the theta series is a modular form of weight n/2"** (stated in terms of
coefficients).

The theta series of a lattice is `Θ(q) = Σ_x q^{(x,x)/2} = Σ_m a_m q^m`, where `a_m` is the number
of points of norm `2m`. This definition says: "there exists a modular form `f` of weight `n/2` for
`SL₂(ℤ)` whose q-expansion has coefficient of `q^m` exactly `a_m`".

* `𝒮ℒ` is Mathlib's notation for `SL₂(ℤ)` (viewed as a subgroup of `GL₂(ℝ)`).
* `qExpansion 1 f` is the expansion (power series) of `f` in `q = e^{2πiτ}`.
* `Set.ncard` is the number of elements of a set (by convention 0 for an infinite set).

**Note**: that even unimodular lattices have this property is a classical theorem (Hecke,
Schoeneberg), but **it is not formalized in this project**. Theorems with this property as a
hypothesis are "conditional". -/
def ThetaIsModular (G : Gram n) : Prop :=
  ∃ f : ModularForm 𝒮ℒ ((n / 2 : ℕ) : ℤ),
    ∀ m : ℕ, coeff m (qExpansion 1 f) = ((vectorsOfNorm G (2 * (m : ℤ))).ncard : ℂ)

/-- A level 1 modular form `f` of weight `n/2` **has extremal shape**:
its q-expansion is `1 + 0·q + ⋯ + 0·q^μ + (something)·q^{μ+1} + ⋯` (with `μ = ⌊n/24⌋`).
The theta series of an even unimodular lattice with minimum at least `2μ + 2` has this shape. -/
def IsExtremalForm (n : ℕ) (f : ModularForm 𝒮ℒ ((n / 2 : ℕ) : ℤ)) : Prop :=
  coeff 0 (qExpansion 1 f) = 1 ∧
    ∀ m : ℕ, 1 ≤ m → m ≤ n / 24 → coeff m (qExpansion 1 f) = 0

/-- **Coefficient of the extremal theta series**: a modular form of weight `n/2` of extremal shape
exists, and every such form has coefficient `K` at `q^{μ+1}` (with `μ = ⌊n/24⌋`).

In lattice terms: this is the modular-form side of "if an extremal even unimodular lattice of
dimension `n` exists, its kissing number is `K`". (The first half, "existence", guarantees that
the second half is not vacuous. Even if the modular form exists, a lattice having it as its
theta series need not exist.) -/
def ExtremalCoeff (n K : ℕ) : Prop :=
  (∃ f : ModularForm 𝒮ℒ ((n / 2 : ℕ) : ℤ), IsExtremalForm n f) ∧
    ∀ f : ModularForm 𝒮ℒ ((n / 2 : ℕ) : ℤ), IsExtremalForm n f →
      coeff (n / 24 + 1) (qExpansion 1 f) = (K : ℂ)

end EEUL
