/-
# Matrix checkers (Bool functions only; does not import Mathlib)

The bodies of the checkers of `RowCheck.lean`. The row-by-row checks of the data
(`EEUL/SL29/B0Checks/*.lean`) import only this file and the data, so the kernel can evaluate them
without Mathlib (which takes several GB just to load).
Correctness of the checkers (if they pass, the matrix identities hold) is proved in `RowCheck.lean`.
-/

namespace EEUL.RowCheck

/-- Dot product of two integer lists (truncated to the shorter one). -/
def dotL : List Int → List Int → Int
  | a :: as, b :: bs => a * b + dotL as bs
  | _, _ => 0

/-- Shape check: `n` rows, each of length `n`. -/
def shapeOK (n : Nat) (A : List (List Int)) : Bool := A.length == n && A.all fun r => r.length == n

/-- Check of row `i`: `(row i of A)·(row j of B) = P[i][j]` for all `j < n`. -/
def rowOK (n : Nat) (A B P : List (List Int)) (i : Nat) : Bool :=
  (List.range n).all fun j => dotL (A.getD i []) (B.getD j []) == (P.getD i []).getD j 0

/-- Transpose check: `A[i][j] = B[j][i]` for all `i, j < n`. -/
def transOK (n : Nat) (A B : List (List Int)) : Bool :=
  (List.range n).all fun i => (List.range n).all fun j => (A.getD i []).getD j 0 == (B.getD j []).getD i 0

/-- Scalar multiple check: `B[i][j] = c · A[i][j]` for all entries. -/
def scaledOK (n : Nat) (c : Int) (A B : List (List Int)) : Bool :=
  (List.range n).all fun i => (List.range n).all fun j => (B.getD i []).getD j 0 == c * (A.getD i []).getD j 0

/-- Scalar matrix check: `A[i][j] = (c if i = j, else 0)`. -/
def scalarOK (n : Nat) (c : Int) (A : List (List Int)) : Bool :=
  (List.range n).all fun i => (List.range n).all fun j => (A.getD i []).getD j 0 == if i = j then c else 0

/-- Check that the diagonal entries are even. -/
def diagEvenOK (n : Nat) (A : List (List Int)) : Bool :=
  (List.range n).all fun i => (A.getD i []).getD i 0 % 2 == 0

/-- Row `i` of the transpose check: `A[i][j] = B[j][i]` for all `j < n`. -/
def transRow (n : Nat) (A B : List (List Int)) (i : Nat) : Bool :=
  (List.range n).all fun j => (A.getD i []).getD j 0 == (B.getD j []).getD i 0

/-- Row `i` of the scalar multiple check. -/
def scaledRow (n : Nat) (c : Int) (A B : List (List Int)) (i : Nat) : Bool :=
  (List.range n).all fun j => (B.getD i []).getD j 0 == c * (A.getD i []).getD j 0

/-- Row `i` of the scalar matrix check. -/
def scalarRow (n : Nat) (c : Int) (A : List (List Int)) (i : Nat) : Bool :=
  (List.range n).all fun j => (A.getD i []).getD j 0 == if i = j then c else 0

end EEUL.RowCheck
