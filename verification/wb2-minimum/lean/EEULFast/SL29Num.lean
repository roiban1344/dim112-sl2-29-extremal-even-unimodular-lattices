/-
# Checker for the numerical hypotheses of Lemma A.2 (run as compiled code; imports neither Mathlib nor EEUL)

From the GSO values used by the enumerator (doubles; the hexadecimal strings of the file are embedded verbatim and
converted to rationals here) and the integer Gram matrix, computes in rational arithmetic (`cert`) the bounding
quantities that appear in the hypotheses of `EEUL.SL29.lemmaC` (`F`, the LDL decomposition for `t`, `Λ`, `R₁`, `s₁`,
`s₂`, `R₂`, `V`, `D`, `Y`, `W`, `ew`, `e`, `ρ`), and checks the hypothesis inequalities in exactly their stated form
(`checks`). Correctness is proved in `EEUL/SL29/NumSound.lean` (kernel).
The computed values themselves are not used in the proof (only the fact that the checks passed), so the contents of
`cert` are arbitrary.

- Instance `Inst`: Gram matrix `G`, GSO `r`, `μ`, radius `R`, target bounds `T` (per coordinate) and `δ`, and `t` for
  `G − tI`. In T and N, `T = []` (0) and `δ = 0`. In C, `T` and `δ` bound all targets of a radius uniformly.
- Per-target check `tauOK`: from the decimal string `s` of target `i` (read by the enumerator with `%lf`) and the true
  target `τ = t b Up / 29`, checks `(1+u)|s_j| + η ≤ T_j` and `Σ_j (|s_j − τ_j| + u|s_j| + η)² ≤ δ²`.
-/

set_option compiler.extract_closed false

namespace EEULFast.SL29Num

/-! ## From strings to rationals -/

def hexDigit (c : Char) : Option Nat :=
  if '0' ≤ c ∧ c ≤ '9' then some (c.toNat - '0'.toNat)
  else if 'a' ≤ c ∧ c ≤ 'f' then some (c.toNat - 'a'.toNat + 10)
  else if 'A' ≤ c ∧ c ≤ 'F' then some (c.toNat - 'A'.toNat + 10)
  else none

def decDigit (c : Char) : Option Nat :=
  if '0' ≤ c ∧ c ≤ '9' then some (c.toNat - '0'.toNat) else none

/-- A sequence of digits (base `b`) as a natural number; 0 if empty. -/
def digitsVal (b : Nat) (dig : Char → Option Nat) : List Char → Option Nat
  | [] => some 0
  | cs => cs.foldlM (fun acc c => (dig c).map fun d => acc * b + d) 0

/-- Split `cs` in two at the first `c` (`none` if there is none). -/
def splitAt? (c : Char) : List Char → Option (List Char × List Char)
  | [] => none
  | x :: xs => if x = c then some ([], xs) else (splitAt? c xs).map fun p => (x :: p.1, p.2)

/-- A signed decimal integer (exponent part: `+8`, `-3`, `12`). -/
def parseIntDec (cs : List Char) : Option Int :=
  match cs with
  | '-' :: ds => if ds.isEmpty then none else (digitsVal 10 decDigit ds).map fun v => -(v : Int)
  | '+' :: ds => if ds.isEmpty then none else (digitsVal 10 decDigit ds).map fun v => (v : Int)
  | ds => if ds.isEmpty then none else (digitsVal 10 decDigit ds).map fun v => (v : Int)

def pow2 (e : Int) : Rat := if 0 ≤ e then ((2 ^ e.toNat : Nat) : Rat) else mkRat 1 (2 ^ (-e).toNat)

/-- The format of C `%a` / Python `float.hex`: `[-]0x<hex>[.<hex>]p<±decimal>`. -/
def parseHexC (cs : List Char) : Option Rat := do
  let (neg, cs) := match cs with | '-' :: r => (true, r) | r => (false, r)
  let rest ← match cs with | '0' :: 'x' :: r => some r | _ => none
  let (m, e) ← splitAt? 'p' rest
  let (ip, fp) := (splitAt? '.' m).getD (m, [])
  guard (!ip.isEmpty)
  let iv ← digitsVal 16 hexDigit ip
  let fv ← digitsVal 16 hexDigit fp
  let ev ← parseIntDec e
  let v : Rat := mkRat ((iv * 16 ^ fp.length + fv : Nat) : Int) (16 ^ fp.length) * pow2 ev
  return if neg then -v else v

/-- The format of Python `repr(float)` (no exponent): `[-]<decimal>[.<decimal>]`. -/
def parseDecC (cs : List Char) : Option Rat := do
  let (neg, cs) := match cs with | '-' :: r => (true, r) | r => (false, r)
  let (ip, fp) := (splitAt? '.' cs).getD (cs, [])
  guard (!ip.isEmpty)
  let iv ← digitsVal 10 decDigit ip
  let fv ← digitsVal 10 decDigit fp
  let v : Rat := mkRat ((iv * 10 ^ fp.length + fv : Nat) : Int) (10 ^ fp.length)
  return if neg then -v else v

/-- Split at spaces and newlines. -/
def tokensAux : List Char → List Char → List (List Char) → List (List Char)
  | [], cur, acc => (if cur.isEmpty then acc else cur.reverse :: acc).reverse
  | c :: cs, cur, acc =>
    if c == ' ' || c == '\n' then tokensAux cs [] (if cur.isEmpty then acc else cur.reverse :: acc)
    else tokensAux cs (c :: cur) acc

def tokens (s : String) : List (List Char) := tokensAux s.toList [] []

/-- Empty on failure (then the length checks fail). -/
def parseAll (p : List Char → Option Rat) (ts : List (List Char)) : List Rat :=
  (ts.mapM p).getD []

/-- GSO file: `n`, `r_0..r_{n-1}`, `μ_{i j}` (`j < i`, in row order). `μ` is `n × n` (0 for `j ≥ i`). -/
def parseGso (n : Nat) (s : String) : List Rat × List (List Rat) :=
  match tokens s with
  | h :: ts =>
    if parseIntDec h != some (n : Int) then ([], []) else
    let vs := parseAll parseHexC ts
    if vs.length != n + n * (n - 1) / 2 then ([], []) else
    let r := vs.take n
    let rest := vs.drop n
    let mu := (List.range n).map fun i =>
      let off := i * (i - 1) / 2
      (List.range n).map fun j => if j < i then rest.getD (off + j) 0 else 0
    (r, mu)
  | [] => ([], [])

/-! ## Sums and constants -/

def sumR (n : Nat) (f : Nat → Rat) : Rat := ((List.range n).map f).sum

def nn : Nat := 56
def u : Rat := mkRat 1 (2 ^ 53)
def uL : Rat := mkRat 1 (2 ^ 64)
def eta : Rat := mkRat 1 (2 ^ 1075)
def etaL : Rat := mkRat 1 (2 ^ 16446)

def qabs (x : Rat) : Rat := if x < 0 then -x else x

/-- Upper bound for a square root: `(⌊√⌈q·P²⌉⌋ + 1) / P`, `P = 2¹⁰⁰` (`q ≥ 0`). Its correctness is verified by
the check (`q ≤ s²`). -/
def sqrtUp (q : Rat) : Rat :=
  let P : Nat := 2 ^ 100
  let N : Nat := (q.num.toNat * (P * P) + q.den - 1) / q.den
  mkRat ((N.sqrt + 1 : Nat) : Int) P

/-! ## Instances -/

structure Inst where
  G : List (List Int)
  r : List Rat
  mu : List (List Rat)
  R : Int
  T : List Rat
  delta : Rat
  t : Rat

def gq (I : Inst) (i j : Nat) : Rat := ((I.G.getD i []).getD j 0 : Int)
def rq (I : Inst) (i : Nat) : Rat := I.r.getD i 1
def mq (I : Inst) (i k : Nat) : Rat := (I.mu.getD i []).getD k 0
def mtq (I : Inst) (i k : Nat) : Rat := if i = k then 1 else if k < i then mq I i k else 0
def Tq (I : Inst) (j : Nat) : Rat := I.T.getD j 0
def lq (L : List (List Rat)) (i k : Nat) : Rat := (L.getD i []).getD k 0
def vq (v : List Rat) (i : Nat) : Rat := v.getD i 0

/-- Certificate values (computed by the checker; their contents are not used in the proof). -/
structure Cert where
  F : Rat
  L : List (List Rat)
  d : List Rat
  Lam : Rat
  R1 : Rat
  s1 : Rat
  s2 : Rat
  R2 : Rat
  V : List (List Rat)
  D : List Rat
  Y : List Rat
  W : List Rat
  ew : List Rat
  e : List Rat
  rho : List Rat

/-- `A = L diag(d) Lᵀ` (`L` unit lower-triangular). -/
def ldl (n : Nat) (A : Nat → Nat → Rat) : List (List Rat) × List Rat := Id.run do
  let mut L : Array (Array Rat) := #[]
  let mut d : Array Rat := #[]
  for i in [0:n] do
    let mut row : Array Rat := Array.replicate n 0
    for k in [0:i] do
      let mut s := A i k
      for j in [0:k] do
        s := s - row[j]! * L[k]![j]! * d[j]!
      row := row.set! k (s / d[k]!)
    let mut s := A i i
    for j in [0:i] do
      s := s - row[j]! * row[j]! * d[j]!
    row := row.set! i 1
    L := L.push row
    d := d.push s
  return (L.toList.map Array.toList, d.toList)

/-- Inverse (lower-triangular) of a unit lower-triangular `M`. Returned as the list of rows of
`V_{jk} = (M⁻¹)_{kj}` (`Σ_k V_{jk} M_{ik} = [i = j]`). -/
def invT (n : Nat) (M : Nat → Nat → Rat) : List (List Rat) := Id.run do
  let mut Mi : Array (Array Rat) := #[]
  for i in [0:n] do
    let mut row : Array Rat := Array.replicate n 0
    for j in [0:i] do
      let mut s : Rat := 0
      for k in [j:i] do
        s := s - M i k * Mi[k]![j]!
      row := row.set! j s
    row := row.set! i 1
    Mi := Mi.push row
  return (List.range n).map fun j => (List.range n).map fun k => Mi[k]![j]!

def cert (I : Inst) : Cert :=
  let n := nn
  let Fsq := sumR n fun i => sumR n fun j => (gq I i j - sumR n fun k => rq I k * mtq I i k * mtq I j k) ^ 2
  let F := sqrtUp Fsq
  let (L, d) := ldl n fun i j => gq I i j - (if i = j then I.t else 0)
  let Lam := ((List.range n).map fun i => sumR n fun j => qabs (gq I i j)).foldl max 0
  let R1 := (I.R : Rat) * (1 + F / I.t)
  let s1 := sqrtUp R1
  let s2 := sqrtUp (Lam + F)
  let R2 := (s1 + s2 * I.delta) ^ 2
  let V := invT n (mtq I)
  let D := (List.range n).map fun j => sumR n fun k => lq V j k ^ 2 / rq I k
  let Y := (List.range n).map fun j => Tq I j + sqrtUp (R2 * vq D j)
  let W := (List.range n).map fun k => Tq I k + sumR (n - 1 - k) fun i => Tq I (k + 1 + i) * qabs (mq I (k + 1 + i) k)
  let ew := (List.range n).map fun k =>
    let m := n - 1 - k
    let pL := (1 + uL) ^ (2 * m)
    (1 + u) * (pL * (3 * (m : Rat) * etaL) + (pL - 1) * vq W k) + u * vq W k + eta
  let e := (List.range n).map fun k =>
    let m := n - 1 - k
    let p := (1 + u) ^ (2 * m)
    p * (vq ew k + 3 * (m : Rat) * eta) + (p - 1) * (vq W k + sumR m fun i => qabs (mq I (k + 1 + i) k) * vq Y (k + 1 + i))
  let rho := (List.range n).map fun i => sqrtUp (R2 / rq I i)
  { F, L, d, Lam, R1, s1, s2, R2, V, D, Y, W, ew, e, rho }

/-! ## Checks (the hypotheses of `lemmaC` in exactly their stated form) -/

def allR (n : Nat) (p : Nat → Bool) : Bool := (List.range n).all p

/-- `r > 0`; `G` is `n × n` and symmetric. -/
def chkBasic (I : Inst) : Bool :=
  I.r.all (fun x => decide (0 < x)) && I.G.length == nn && I.G.all (·.length == nn) &&
  allR nn (fun i => allR nn fun j => gq I i j == gq I j i)

/-- 1: form error. -/
def chkForm (I : Inst) (c : Cert) : Bool :=
  decide (0 ≤ c.F) && decide (0 < I.t) &&
  decide ((sumR nn fun i => sumR nn fun j => (gq I i j - sumR nn fun k => rq I k * mtq I i k * mtq I j k) ^ 2) ≤ c.F ^ 2) &&
  -- G − tI = L diag(d) Lᵀ、d ≥ 0
  allR nn (fun i => allR nn fun j =>
    gq I i j - (if i = j then I.t else 0) == sumR nn fun k => vq c.d k * lq c.L i k * lq c.L j k) &&
  allR nn (fun k => decide (0 ≤ vq c.d k)) &&
  allR nn (fun i => decide ((sumR nn fun j => qabs (gq I i j)) ≤ c.Lam)) &&
  decide ((I.R : Rat) * (1 + c.F / I.t) ≤ c.R1) && decide (0 ≤ c.s1) && decide (c.R1 ≤ c.s1 ^ 2) &&
  decide (0 ≤ c.s2) && decide (c.Lam + c.F ≤ c.s2 ^ 2) && decide (0 ≤ I.delta) &&
  decide ((c.s1 + c.s2 * I.delta) ^ 2 ≤ c.R2)

/-- 2: coordinate box. -/
def chkBox (I : Inst) (c : Cert) : Bool :=
  allR nn (fun i => allR nn fun j => (sumR nn fun k => lq c.V j k * mtq I i k) == if i = j then 1 else 0) &&
  allR nn (fun j => decide ((sumR nn fun k => lq c.V j k ^ 2 / rq I k) ≤ vq c.D j)) &&
  allR nn (fun j => decide (0 ≤ vq c.Y j - Tq I j) && decide (c.R2 * vq c.D j ≤ (vq c.Y j - Tq I j) ^ 2))

/-- 3: center error. -/
def chkCenter (I : Inst) (c : Cert) : Bool :=
  allR nn (fun k =>
    let m := nn - 1 - k
    let pL := (1 + uL) ^ (2 * m)
    let p := (1 + u) ^ (2 * m)
    decide (Tq I k + (sumR m fun i => Tq I (k + 1 + i) * qabs (mq I (k + 1 + i) k)) ≤ vq c.W k) &&
    decide (0 ≤ vq c.ew k) &&
    decide ((1 + u) * (pL * (3 * (m : Rat) * etaL) + (pL - 1) * vq c.W k) + u * vq c.W k + eta ≤ vq c.ew k) &&
    decide (p * (vq c.ew k + 3 * (m : Rat) * eta)
      + (p - 1) * (vq c.W k + sumR m fun i => qabs (mq I (k + 1 + i) k) * vq c.Y (k + 1 + i)) ≤ vq c.e k) &&
    decide (0 ≤ vq c.e k))

/-- 4: `ρ` and `H < R + 1/2`. -/
def chkTop (I : Inst) (c : Cert) : Bool :=
  allR nn (fun i => decide (0 ≤ vq c.rho i) && decide (c.R2 / rq I i ≤ vq c.rho i ^ 2)) &&
  decide ((1 + u) ^ (3 * nn + 2) * (c.R2 + sumR nn fun i => rq I i * (2 * vq c.rho i * (vq c.e i + eta) + (vq c.e i + eta) ^ 2))
    + (1 + u) ^ (3 * nn) * (sumR nn fun i => eta * ((1 + u) ^ 2 * rq I i + (1 + u) + 1)) < (I.R : Rat) + 1 / 2)

def checks (I : Inst) (c : Cert) : Bool := chkBasic I && chkForm I c && chkBox I c && chkCenter I c && chkTop I c

/-- **Check of an instance.** -/
def instCheck (I : Inst) : Bool := checks I (cert I)

/-! ## Global data and the target checks -/

structure NumData where
  GT : List (List Int)
  GN : List (List Int)
  Up : List (List Int)
  gsoT : String
  gsoN : String
  tT : Rat
  tN : Rat
  /-- Per radius: (radius, per-coordinate bound on `|τ̃|`, bound on `|τ̃ − τ|`) -/
  groups : List (Int × List Rat × Rat)
  /-- Fingerprint (for comparison with the values read by Python `float.fromhex`):
  `Σ (i+1) r_i + Σ (n i + j + 1) μ_{ij}` -/
  fpT : Rat
  fpN : Rat

def fingerprint (r : List Rat) (mu : List (List Rat)) : Rat :=
  sumR nn (fun i => ((i + 1 : Nat) : Rat) * r.getD i 0) +
  sumR nn (fun i => sumR nn fun j => ((nn * i + j + 1 : Nat) : Rat) * (mu.getD i []).getD j 0)

-- Written with projections (so that kernel proofs can extract `.G` etc. syntactically; destructuring a `let` tuple
-- might force evaluation of the parsing)
def instT (N : NumData) : Inst :=
  { G := N.GT, r := (parseGso nn N.gsoT).1, mu := (parseGso nn N.gsoT).2, R := 116, T := [], delta := 0, t := N.tT }

def instN (N : NumData) : Inst :=
  { G := N.GN, r := (parseGso nn N.gsoN).1, mu := (parseGso nn N.gsoN).2, R := 232, T := [], delta := 0, t := N.tN }

def instC (N : NumData) (g : Int × List Rat × Rat) : Inst :=
  { G := N.GN, r := (parseGso nn N.gsoN).1, mu := (parseGso nn N.gsoN).2, R := g.1, T := g.2.1, delta := g.2.2,
    t := N.tN }

/-- Fingerprint comparison (confirms that the GSO is read the same way as in Python; not used for correctness). -/
def fpCheck (N : NumData) : Bool :=
  (let (r, mu) := parseGso nn N.gsoT; fingerprint r mu == N.fpT && r.length == nn) &&
  (let (r, mu) := parseGso nn N.gsoN; fingerprint r mu == N.fpN && r.length == nn)

def checkT (N : NumData) : Bool := instCheck (instT N)
def checkN (N : NumData) : Bool := instCheck (instN N)
def checkGroups (N : NumData) : Bool := N.groups.all fun g => instCheck (instC N g)

/-- `v M` (integers; `M` is a list of `n` rows of length `n`). -/
def vecMatI (n : Nat) (v : List Int) (M : List (List Int)) : List Int :=
  (List.range n).map fun j => ((List.range n).map fun i => v.getD i 0 * (M.getD i []).getD j 0).sum

/-- One target: string `s`, representative `tv` in `B₀`, radius `rad`. The true target is `τ = (tv b Up) / 29`. -/
def tauOne (N : NumData) (b : List (List Int)) (rad : Int) (tv : List Int) (s : String) : Bool :=
  match N.groups.find? (fun g => g.1 == rad) with
  | none => false
  | some g =>
    let sv := parseAll parseDecC (tokens s)
    let t29 := vecMatI nn (vecMatI nn tv b) N.Up
    sv.length == nn && tv.length == nn &&
    allR nn (fun j => decide ((1 + u) * qabs (vq sv j) + eta ≤ vq g.2.1 j)) &&
    decide ((sumR nn fun j => (qabs (vq sv j - ((t29.getD j 0 : Int) : Rat) / 29) + u * qabs (vq sv j) + eta) ^ 2)
      ≤ g.2.2 ^ 2)

/-- Per-lattice target check (`targets` is `LatData.targets`). -/
def tauOK (N : NumData) (b : List (List Int)) (targets : List (Int × List Int)) (taus : List String) : Bool :=
  taus.length == targets.length &&
  allR targets.length fun i => tauOne N b (targets.getD i (0, [])).1 (targets.getD i (0, [])).2 (taus.getD i "")

end EEULFast.SL29Num
