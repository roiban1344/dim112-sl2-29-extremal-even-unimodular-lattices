/-
# Checkers for rectangular matrices and identities mod p (Bool functions only; does not import Mathlib)

Extends `EEUL.Lattice.RowCheckCore` (`A Bᵀ = P` for square matrices) to rectangular matrices and
congruences mod `p`. Correctness is proved in `EEUL/SL29/ModCheck.lean` (with Mathlib).
-/
import EEUL.Lattice.RowCheckCore

namespace EEUL.SL29

open EEUL.RowCheck

/-- Shape check: `m` rows, each of length `n`. -/
def shapeR (m n : Nat) (A : List (List Int)) : Bool := A.length == m && A.all fun r => r.length == n

/-- Row `i`: `(row i of A)·(row j of Bt) ≡ P[i][j] (mod p)` for all `j < n`. -/
def modRow (p : Int) (n : Nat) (A Bt P : List (List Int)) (i : Nat) : Bool :=
  (List.range n).all fun j => (dotL (A.getD i []) (Bt.getD j []) - (P.getD i []).getD j 0) % p == 0

/-- Row `i`: `A_i·Bt_j ≡ C_i·Dt_j (mod p)` for all `j < n`. -/
def modRow2 (p : Int) (n : Nat) (A Bt C Dt : List (List Int)) (i : Nat) : Bool :=
  (List.range n).all fun j =>
    (dotL (A.getD i []) (Bt.getD j []) - dotL (C.getD i []) (Dt.getD j [])) % p == 0

/-- Rectangular transpose check: `A[i][j] = B[j][i]` for all `i < m`, `j < n`. -/
def transR (m n : Nat) (A B : List (List Int)) : Bool :=
  (List.range m).all fun i => (List.range n).all fun j => (A.getD i []).getD j 0 == (B.getD j []).getD i 0

end EEUL.SL29
