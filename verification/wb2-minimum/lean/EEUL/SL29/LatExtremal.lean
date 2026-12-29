/-
# Extremality of the lattices of type W_b² (assembling the pieces; ordinary proofs, checked by the kernel)

When the data `D : EEULFast.SL29.LatData` pass the checker `checkLat common D`, then, from the facts
supplied by the three enumerations (hypotheses), `Gram` is the Gram matrix of an extremal even
unimodular lattice (even, unimodular, nonzero elements have norm ≥ 10). This is Lemma 5.7 of
`proof/ch5-wb2.typ`.

Hypotheses (facts about the output of the enumerator; the run data are in `certificates/Wb2/`):
- `hN` (run N): the Gram matrix `GN` of the basis `NN` of `M'` has no nonzero element of norm `≤ 232`.
- `hT1` (run T and the orbits): every `x` with nonzero class and `q ≤ 116` is moved by a word in
  the generators to the class of one of the representatives.
- `hT2` (run T): every element of the class of representative `k` has `q ≥ t_k`.
- `hT3` (run T): every element of a partner class in state 0 has `q ≥` the table value, and every
  element of a partner class in state 1 has `q > 116`.
- `hC` (run C): for each target `i`, `q(t_i + y·NN) > r_i` for every `y`.
Everything else (the frame of the lattice, the Gram matrix, unimodularity, invariance, `Γ` being a
graph, the arithmetic of the partner states) is checked by the checker.
-/
import EEUL.SL29.LatSound
import EEUL.SL29.CommonEq

namespace EEUL.SL29

open EEUL EEUL.RowCheck Matrix EEULFast.SL29 B0

/-- Action of a word in the generators (on `B₀`, row vectors). A letter 0 is generator 1, anything else is
generator 2. -/
def actW : List ℕ → (Fin 56 → ℤ) → (Fin 56 → ℤ)
  | [], x => x
  | g :: w, x => actW w (x ᵥ* (if g = 0 then G1 else G2))

/-- Action of a word in the generators on the classes. -/
def clsW : List ℕ → (Fin 8 → ZMod 29) → (Fin 8 → ZMod 29)
  | [], c => c
  | g :: w, c => clsW w (c ᵥ* (if g = 0 then A1m else A2m).map cz)

lemma qb_actW (w : List ℕ) (x : Fin 56 → ℤ) : qnorm Bm (actW w x) = qnorm Bm x := by
  induction w generalizing x with
  | nil => rfl
  | cons g w ih => simp only [actW]; rw [ih]; split_ifs <;> simp [qb_act₁, qb_act₂]

lemma cls_actW (w : List ℕ) (x : Fin 56 → ℤ) : cls (actW w x) = clsW w (cls x) := by
  induction w generalizing x with
  | nil => rfl
  | cons g w ih => simp only [actW, clsW]; rw [ih]; split_ifs <;> simp [cls_act₁, cls_act₂]

lemma cls_add (x y : Fin 56 → ℤ) : cls (x + y) = cls x + cls y := by
  ext j; simp [cls, add_vecMul]

lemma cls_sub (x y : Fin 56 → ℤ) : cls (x - y) = cls x - cls y := by
  ext j; simp [cls, sub_vecMul]

/-- The map to `ZMod 29` and `% 29`. -/
lemma cz_mod (a : ℤ) : cz (a % 29) = cz a := by simp only [cz, eq_intCast]; exact ZMod.intCast_mod a 29

/-- Meaning of the class computation of the machine-code checker (`modV (vecMat n v A)`). -/
lemma cz_vecMat_modR {m n : ℕ} (v : List ℤ) (hv : v.length = m) (A : List (List ℤ)) (hA : shp m n A = true) :
    (cz ∘ toV n (modV (vecMat n v A))) = (cz ∘ toV m v) ᵥ* (ofRowsR m n A).map cz := by
  ext j
  simp only [Function.comp]
  rw [toV_modV (vecMat n v A) (vecMat_length v A) j, cz_mod, toV_vecMat hv hA]
  exact RingHom.map_vecMul cz _ _ j

lemma cz_vecMat_mod (v : List ℤ) (hv : v.length = 8) (A : List (List ℤ)) (hA : shp 8 8 A = true) :
    (cz ∘ toV 8 (modV (vecMat 8 v A))) = (cz ∘ toV 8 v) ᵥ* (ofRowsR 8 8 A).map cz := cz_vecMat_modR v hv A hA

lemma applyWord_length (A1 A2 : List (List ℤ)) (v : List ℤ) (hv : v.length = 8) (w : List ℕ) :
    (applyWord A1 A2 v w).length = 8 := by
  induction w generalizing v with
  | nil => exact hv
  | cons g w ih => simp only [applyWord]; apply ih; rw [modV_length, vecMat_length]

lemma cz_applyWord (v : List ℤ) (hv : v.length = 8) (w : List ℕ) :
    (cz ∘ toV 8 (applyWord common.A1 common.A2 v w)) = clsW w (cz ∘ toV 8 v) := by
  induction w generalizing v with
  | nil => rfl
  | cons g w ih =>
    simp only [applyWord, clsW]
    rw [ih _ (by rw [modV_length, vecMat_length])]
    congr 1
    split_ifs
    · rw [cz_vecMat_mod v hv _ common_shA1, common_A1m]
    · rw [cz_vecMat_mod v hv _ common_shA2, common_A2m]

/-- The class of representative `k` and its table minimum. -/
def repC (k : ℕ) : Fin 8 → ZMod 29 := cz ∘ toV 8 (common.reps.getD k ([], 0)).1
def repTm (k : ℕ) : ℤ := (common.reps.getD k ([], 0)).2

/-- The partner class (`c Φ` if `s = 1`, `c Ψ` if `s = 2`). -/
def partnerC (D : LatData) (k s : ℕ) : Fin 8 → ZMod 29 :=
  repC k ᵥ* (ofRowsR 8 8 (if s = 1 then D.Phi else D.Psi)).map cz

/-- The partner data (the two sides of `k` are at `2k`, `2k+1`). -/
def part (D : LatData) (k s : ℕ) : ℕ × ℕ × ℤ × ℕ × List ℕ := D.partners.getD (2 * k + (s - 1)) (0, 0, 0, 0, [])

lemma cls_toV_eq (t : List ℤ) (ht : t.length = 56) :
    (cz ∘ toV 8 (modV (vecMat 8 t common.P0))) = cls (toV 56 t) := by
  have hP : shp 56 8 common.P0 = true := by rw [common_P0]; exact rP0
  rw [cz_vecMat_modR t ht _ hP]
  unfold cls; rw [cast_vecMul]; congr 1

lemma zero_of_cz_mod (ct : List ℤ) (hl : ct.length = 8) (hr : ∀ j : Fin 8, 0 ≤ toV 8 ct j ∧ toV 8 ct j < 29)
    (h0 : (cz ∘ toV 8 ct) = 0) : ct = List.replicate 8 0 := by
  apply List.ext_getElem (by rw [hl, List.length_replicate])
  intro j h1 h2
  have hj : j < 8 := by omega
  have := congrFun h0 ⟨j, hj⟩
  simp only [Function.comp, Pi.zero_apply, cz, eq_intCast] at this
  have hd := (ZMod.intCast_zmod_eq_zero_iff_dvd _ 29).1 this
  obtain ⟨a, b⟩ := hr ⟨j, hj⟩
  have : toV 8 ct ⟨j, hj⟩ = 0 := by omega
  simp only [toV, List.getD_eq_getElem _ _ h1] at this
  rw [List.getElem_replicate]; exact this

/-- What the check of one partner gives. -/
structure PartnerOK (D : LatData) (k s : ℕ) : Prop where
  ne : partnerC D k s ≠ 0
  tab : (part D k s).2.1 = 0 → 232 < repTm k + (part D k s).2.2.1
  skip : (part D k s).2.1 = 1 → 232 - repTm k < 118
  cvp : (part D k s).2.1 ≠ 0 → (part D k s).2.1 ≠ 1 →
    (part D k s).2.2.2.1 < D.targets.length ∧
    ((D.targets.getD (part D k s).2.2.2.1 (0, [])).2).length = 56 ∧
    232 - repTm k ≤ (D.targets.getD (part D k s).2.2.2.1 (0, [])).1 ∧
    clsW (part D k s).2.2.2.2 (partnerC D k s) = cls (toV 56 (D.targets.getD (part D k s).2.2.2.1 (0, [])).2)

theorem partnerOK_of_check {D : LatData} (hm : checkMat common D = true) {k s : ℕ} (hs : s = 1 ∨ s = 2)
    (h : checkPartner common D k s (part D k s) = true) : PartnerOK D k s := by
  have F := matFacts_of_check hm
  rcases hrt : common.reps.getD k ([], 0) with ⟨r, tm⟩
  have hrC : repC k = cz ∘ toV 8 r := by simp only [repC, hrt]
  have hrT : repTm k = tm := by simp only [repTm, hrt]
  rcases hp : part D k s with ⟨s', st, val, ti, w⟩
  unfold checkPartner at h
  rw [hrt, hp] at h
  simp only [Bool.and_eq_true, beq_iff_eq, bne_iff_ne, ne_eq] at h
  obtain ⟨⟨⟨hs', hr⟩, hne⟩, hrest⟩ := h
  have hM : shp 8 8 (if s = 1 then D.Phi else D.Psi) = true := by split_ifs <;> simp [F.shPhi, F.shPsi]
  have hct : (cz ∘ toV 8 (modV (vecMat 8 r (if s = 1 then D.Phi else D.Psi)))) = partnerC D k s := by
    rw [cz_vecMat_mod r hr _ hM, partnerC, hrC]
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro h0
    apply hne
    apply zero_of_cz_mod _ (by rw [modV_length, vecMat_length])
    · intro j
      rw [toV_modV _ (vecMat_length _ _) j]
      exact ⟨Int.emod_nonneg _ (by norm_num), Int.emod_lt_of_pos _ (by norm_num)⟩
    · rw [hct, h0]
  · rw [hp]; intro h0; subst h0; simp only [if_true] at hrest
    rw [hrT]; exact of_decide_eq_true hrest
  · rw [hp]; intro h1; subst h1; simp only [one_ne_zero, ite_false, ite_true] at hrest
    rw [hrT]; exact of_decide_eq_true hrest
  · rw [hp]; intro h0 h1
    simp only [h0, h1, ite_false, Bool.and_eq_true, decide_eq_true_eq] at hrest
    obtain ⟨hti, hrest⟩ := hrest
    rcases htg : D.targets.getD ti (0, []) with ⟨rad, t⟩
    rw [htg] at hrest
    simp only [Bool.and_eq_true, beq_iff_eq, decide_eq_true_eq] at hrest
    obtain ⟨⟨htl, hrad⟩, hw⟩ := hrest
    refine ⟨hti, htl, by rw [hrT]; exact hrad, ?_⟩
    rw [← hct, ← cz_applyWord _ (by rw [modV_length, vecMat_length]) w, hw, cls_toV_eq t htl]

lemma qnorm_conjR (A : Matrix (Fin 112) (Fin 56) ℤ) (G : Gram 56) (z : Fin 112 → ℤ) :
    qnorm (A * G * Aᵀ) z = qnorm G (z ᵥ* A) := by
  unfold qnorm form
  rw [← mulVec_mulVec, ← mulVec_mulVec, dotProduct_mulVec, mulVec_transpose]

lemma qnorm_add' {n : ℕ} (P Q : Gram n) (z : Fin n → ℤ) : qnorm (P + Q) z = qnorm P z + qnorm Q z := by
  unfold qnorm form; rw [add_mulVec, dotProduct_add]

lemma qnorm_smul' {n : ℕ} (c : ℤ) (P : Gram n) (z : Fin n → ℤ) : qnorm (c • P) z = c * qnorm P z := by
  unfold qnorm form; rw [smul_mulVec, dotProduct_smul, smul_eq_mul]

lemma common_bm : ofRowsR 56 56 common.b = Bm := by rw [common_b]; rfl
lemma common_g1m : ofRowsR 56 56 common.g1 = G1 := by rw [common_g1]; rfl
lemma common_g2m : ofRowsR 56 56 common.g2 = G2 := by rw [common_g2]; rfl
lemma common_P0m : ofRowsR 56 8 common.P0 = P0m := by rw [common_P0]

section
variable {D : LatData} (F : MatFacts common D)
include F

/-- Elements of `L`: `(x, y) = (z X1, z X2)`. -/
def Lmem (D : LatData) (x y : Fin 56 → ℤ) : Prop :=
  ∃ z : Fin 112 → ℤ, x = z ᵥ* ofRowsR 112 56 D.X1 ∧ y = z ᵥ* ofRowsR 112 56 D.X2

lemma lat_norm (z : Fin 112 → ℤ) :
    29 * qnorm (ofRowsR 112 112 D.Gram) z
      = qnorm Bm (z ᵥ* ofRowsR 112 56 D.X1) + qnorm Bm (z ᵥ* ofRowsR 112 56 D.X2) := by
  rw [← qnorm_smul', ← F.norm, qnorm_add', qnorm_conjR, qnorm_conjR, common_bm]

lemma lat_act (w : List ℕ) {x y : Fin 56 → ℤ} (h : Lmem D x y) : Lmem D (actW w x) (actW w y) := by
  induction w generalizing x y with
  | nil => exact h
  | cons g w ih =>
    apply ih
    obtain ⟨z, rfl, rfl⟩ := h
    by_cases hg : g = 0
    · refine ⟨z ᵥ* ofRowsR 112 112 D.K1, ?_, ?_⟩ <;> simp only [hg, ite_true] <;>
        rw [vecMul_vecMul, vecMul_vecMul, ← common_g1m]
      · rw [F.inv1₁]
      · rw [F.inv1₂]
    · refine ⟨z ᵥ* ofRowsR 112 112 D.K2, ?_, ?_⟩ <;> simp only [hg, ite_false] <;>
        rw [vecMul_vecMul, vecMul_vecMul, ← common_g2m]
      · rw [F.inv2₁]
      · rw [F.inv2₂]

lemma lat_graph (z : Fin 112 → ℤ) :
    cls (z ᵥ* ofRowsR 112 56 D.X2) = cls (z ᵥ* ofRowsR 112 56 D.X1) ᵥ* (ofRowsR 8 8 D.Phi).map cz := by
  have hc : (ofRowsR 112 56 D.X2 * P0m).map cz = (ofRowsR 112 56 D.X1 * P0m * ofRowsR 8 8 D.Phi).map cz := by
    apply cast_congr; intro i j; have := F.graph i j; rw [common_P0m] at this; exact this
  unfold cls
  rw [vecMul_vecMul, cast_vecMul, hc, Matrix.map_mul, ← vecMul_vecMul, ← cast_vecMul, vecMul_vecMul]

lemma phipsi_one : (ofRowsR 8 8 D.Phi).map cz * (ofRowsR 8 8 D.Psi).map cz = 1 := by
  rw [← Matrix.map_mul, ← Matrix.map_one cz (map_zero cz) (map_one cz)]
  apply cast_congr; exact F.phipsi

lemma lat_graph' (z : Fin 112 → ℤ) :
    cls (z ᵥ* ofRowsR 112 56 D.X1) = cls (z ᵥ* ofRowsR 112 56 D.X2) ᵥ* (ofRowsR 8 8 D.Psi).map cz := by
  rw [lat_graph F, vecMul_vecMul, phipsi_one F, vecMul_one]

lemma lat_ne (z : Fin 112 → ℤ) (hz : z ≠ 0) :
    ¬ (z ᵥ* ofRowsR 112 56 D.X1 = 0 ∧ z ᵥ* ofRowsR 112 56 D.X2 = 0) := by
  rintro ⟨h1, h2⟩
  apply hz
  have hG : z ᵥ* ((29 : ℤ) • ofRowsR 112 112 D.Gram) = 0 := by
    rw [← F.norm, vecMul_add, ← vecMul_vecMul, ← vecMul_vecMul, h1, ← vecMul_vecMul, ← vecMul_vecMul, h2]
    simp
  rw [vecMul_smul] at hG
  have hG' : z ᵥ* ofRowsR 112 112 D.Gram = 0 := smul_right_injective _ (by norm_num : (29 : ℤ) ≠ 0) (by simpa using hG)
  calc z = z ᵥ* (ofRowsR 112 112 D.Gram * ofRowsR 112 112 D.H) := by rw [F.gram_inv, vecMul_one]
    _ = 0 := by rw [← vecMul_vecMul, hG', zero_vecMul]

end

/-- The one-sided argument. `(u, v)` is `(x, y)` or `(y, x)`, and `M` is `Φ` or `Ψ` (`s = 1, 2`). -/
theorem side_core {D : LatData} (F : MatFacts common D) {s : ℕ} (hs : s = 1 ∨ s = 2)
    (PO : ∀ k, k < common.reps.length → PartnerOK D k s)
    (hN : ∀ y : Fin 56 → ℤ, y ≠ 0 → 232 < qnorm GNm y)
    (hT1 : ∀ x : Fin 56 → ℤ, cls x ≠ 0 → qnorm Bm x ≤ 116 →
      ∃ w : List ℕ, ∃ k, k < common.reps.length ∧ cls (actW w x) = repC k)
    (hT2 : ∀ k, k < common.reps.length → ∀ x, cls x = repC k → repTm k ≤ qnorm Bm x)
    (hT3 : ∀ k, k < common.reps.length →
      ((part D k s).2.1 = 0 → ∀ x, cls x = partnerC D k s → (part D k s).2.2.1 ≤ qnorm Bm x) ∧
      ((part D k s).2.1 = 1 → ∀ x, cls x = partnerC D k s → 116 < qnorm Bm x))
    (hC : ∀ i, i < D.targets.length → ∀ y : Fin 56 → ℤ,
      (D.targets.getD i (0, [])).1 < qnorm Bm (toV 56 (D.targets.getD i (0, [])).2 + y ᵥ* NNm))
    (u v : Fin 56 → ℤ)
    (hgr : ∀ w, cls (actW w v) = cls (actW w u) ᵥ* (ofRowsR 8 8 (if s = 1 then D.Phi else D.Psi)).map cz)
    (hne : ¬ (u = 0 ∧ v = 0)) (hle : qnorm Bm u ≤ qnorm Bm v) (hsum : qnorm Bm u + qnorm Bm v ≤ 232) : False := by
  by_cases hcu : cls u = 0
  · have hcv : cls v = 0 := by have := hgr []; simp only [actW] at this; rw [this, hcu, zero_vecMul]
    by_cases hu0 : u = 0
    · have hv0 : v ≠ 0 := fun h => hne ⟨hu0, h⟩
      have := hM_of_N hN v hcv hv0
      rw [hu0, qnorm_zero] at hsum; omega
    · have := hM_of_N hN u hcu hu0; omega
  · have hu116 : qnorm Bm u ≤ 116 := by omega
    obtain ⟨w, k, hk, hcl⟩ := hT1 u hcu hu116
    have P := PO k hk
    have htm : repTm k ≤ qnorm Bm u := by have := hT2 k hk _ hcl; rwa [qb_actW] at this
    have hcv : cls (actW w v) = partnerC D k s := by rw [hgr w, hcl]; rfl
    obtain ⟨h3a, h3b⟩ := hT3 k hk
    by_cases h0 : (part D k s).2.1 = 0
    · have := h3a h0 _ hcv; rw [qb_actW] at this
      have := P.tab h0; omega
    · by_cases h1 : (part D k s).2.1 = 1
      · have hv := h3b h1 _ hcv; rw [qb_actW] at hv
        obtain ⟨r, hr⟩ := qb_even v
        have := P.skip h1; omega
      · obtain ⟨hti, htl, hrad, hw⟩ := P.cvp h0 h1
        set t := (D.targets.getD (part D k s).2.2.2.1 (0, [])).2
        set w' := (part D k s).2.2.2.2
        have hc0 : cls (actW w' (actW w v) - toV 56 t) = 0 := by
          rw [cls_sub, cls_actW, hcv, hw, sub_self]
        obtain ⟨y'', hy''⟩ := ker_cls _ hc0
        have heq : actW w' (actW w v) = toV 56 t + y'' ᵥ* NNm := by rw [← hy'']; abel
        have := hC _ hti y''
        rw [← heq, qb_actW, qb_actW] at this
        omega

/-- **Extremality of the lattices of type W_b²**. For data `D` that pass the checker, from the facts
supplied by the three enumerations (the hypotheses), `Gram` is an extremal even unimodular lattice
(`IsExtremal`: even unimodular with minimum exactly 10; the value 10 is attained by the witness `wit`). -/
theorem lat_extremal {D : LatData} (hchk : checkLat common D = true)
    (hN : ∀ y : Fin 56 → ℤ, y ≠ 0 → 232 < qnorm GNm y)
    (hT1 : ∀ x : Fin 56 → ℤ, cls x ≠ 0 → qnorm Bm x ≤ 116 →
      ∃ w : List ℕ, ∃ k, k < common.reps.length ∧ cls (actW w x) = repC k)
    (hT2 : ∀ k, k < common.reps.length → ∀ x, cls x = repC k → repTm k ≤ qnorm Bm x)
    (hT3 : ∀ k, k < common.reps.length → ∀ s, (s = 1 ∨ s = 2) →
      ((part D k s).2.1 = 0 → ∀ x, cls x = partnerC D k s → (part D k s).2.2.1 ≤ qnorm Bm x) ∧
      ((part D k s).2.1 = 1 → ∀ x, cls x = partnerC D k s → 116 < qnorm Bm x))
    (hC : ∀ i, i < D.targets.length → ∀ y : Fin 56 → ℤ,
      (D.targets.getD i (0, [])).1 < qnorm Bm (toV 56 (D.targets.getD i (0, [])).2 + y ᵥ* NNm)) :
    IsExtremal (ofRowsR 112 112 D.Gram) := by
  unfold checkLat at hchk
  simp only [Bool.and_eq_true] at hchk
  obtain ⟨hm, hp⟩ := hchk
  have F := matFacts_of_check hm
  unfold checkPartners at hp
  simp only [Bool.and_eq_true, beq_iff_eq, List.all_eq_true, List.mem_range] at hp
  obtain ⟨_, hp⟩ := hp
  have PO : ∀ s, (s = 1 ∨ s = 2) → ∀ k, k < common.reps.length → PartnerOK D k s := by
    intro s hs k hk
    obtain ⟨h1, h2⟩ := hp k hk
    rcases hs with rfl | rfl
    · exact partnerOK_of_check hm (Or.inl rfl) (by simpa [part] using h1)
    · exact partnerOK_of_check hm (Or.inr rfl) (by simpa [part] using h2)
  have hsym : ∀ i j, ofRowsR 112 112 D.Gram i j = ofRowsR 112 112 D.Gram j i := fun i j => by
    have := congrFun (congrFun F.gram_symm j) i; simpa [transpose_apply] using this
  have hEven : IsEven (ofRowsR 112 112 D.Gram) :=
    (isEven_iff_diag hsym).2 (fun i => Int.even_iff.2 (F.gram_diag i))
  have hmin : ∀ z : Fin 112 → ℤ, z ≠ 0 → 10 ≤ qnorm (ofRowsR 112 112 D.Gram) z := by
    intro z hz
    by_contra hlt
    obtain ⟨r, hr⟩ := hEven z
    have h8 : qnorm (ofRowsR 112 112 D.Gram) z ≤ 8 := by omega
    have hn := lat_norm F z
    set x := z ᵥ* ofRowsR 112 56 D.X1
    set y := z ᵥ* ofRowsR 112 56 D.X2
    have hsum : qnorm Bm x + qnorm Bm y ≤ 232 := by omega
    have hne := lat_ne F z hz
    have hL : Lmem D x y := ⟨z, rfl, rfl⟩
    by_cases hle : qnorm Bm x ≤ qnorm Bm y
    · refine side_core F (Or.inl rfl) (PO 1 (Or.inl rfl)) hN hT1 hT2 (fun k hk => hT3 k hk 1 (Or.inl rfl)) hC
        x y ?_ hne hle hsum
      intro w
      obtain ⟨z', h1, h2⟩ := lat_act F w hL
      rw [h1, h2, lat_graph F]; rfl
    · refine side_core F (Or.inr rfl) (PO 2 (Or.inr rfl)) hN hT1 hT2 (fun k hk => hT3 k hk 2 (Or.inr rfl)) hC
        y x ?_ (fun ⟨a, b⟩ => hne ⟨b, a⟩) (by omega) (by omega)
      intro w
      obtain ⟨z', h1, h2⟩ := lat_act F w hL
      rw [h1, h2, lat_graph' F]; rfl
  have hw : qnorm (ofRowsR 112 112 D.Gram) (toV 112 D.wit) = 10 := by
    have := F.wit_norm
    unfold qnorm form
    rw [← this, dotProduct_comm, ← vecMul_transpose, F.gram_symm, dotProduct_comm]
  have hw0 : toV 112 D.wit ≠ 0 := by
    intro h; rw [h, qnorm_zero] at hw; norm_num at hw
  have h10 : extremalMin 112 = 10 := by decide
  refine ⟨⟨⟨hsym, fun z hz => by have := hmin z hz; omega⟩, hEven, isUnimodular_of_mul_eq_one F.gram_inv⟩, ?_⟩
  rw [h10]
  exact ⟨⟨_, hw0, hw⟩, hmin⟩

end EEUL.SL29
