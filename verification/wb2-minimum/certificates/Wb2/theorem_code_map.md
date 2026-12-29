# Theorem–code map: extremality of L112.03–L112.14 (type W_b²)

*Not reviewed by a person.*

This file connects each hypothesis of the reduction lemma to the computation that supplies it, the exact check that turns
the run output into the hypothesis, and what has to be trusted. It is written so that a referee can see which parts are
mathematics, which are checked data, and which rest on the completeness of an enumeration. Paths are relative to
`certificates/Wb2/`; `assets/` are the release assets (`code/verify/fetch.sh`).

**How to read the labels.**

- **exhaustive**: the hypothesis is a statement "for all integer vectors …" and is obtained from a complete enumeration.
  Nothing short of re-running the enumeration (or re-proving its completeness) checks it. The output files record what
  the run printed. They are not certificates.
- **witness**: the hypothesis is checked from stored data alone (a matrix identity, a vector of norm 10, a word in the
  generators). A checker can verify it without enumeration.
- **proved (kernel)**: a Lean theorem checked by the kernel, standard axioms only.
- **checked (native)**: a Lean `native_decide` check; this trusts the Lean compiler and runtime.
- sha256 values fix *which* files were used. They do not show that an enumeration was complete.

Agreement with an independent enumeration by fplll is a cross-check. It is not part of the proof, and the two
routes share the Gram matrix, the glue, the class map, the group action, the target lists and the reduction lemma.

## 0. Names, files, and the statement

| lattice | W_b² class | CVP targets / outputs | Lean theorem |
|---|---|---|---|
| L112.03 | 63 | `assets/runs/cvp/L112.03.tg`, `recorded/cvp/L112.03.out` | `EEUL.SL29.L112_03_extremal` |
| L112.04 | 66 | `assets/runs/cvp/L112.04.tg`, `recorded/cvp/L112.04.out` | `EEUL.SL29.L112_04_extremal` |
| L112.05 | 137 | `assets/runs/cvp/L112.05.tg`, `recorded/cvp/L112.05.out` | `EEUL.SL29.L112_05_extremal` |
| L112.06 | 139 | `assets/runs/cvp/L112.06.tg`, `recorded/cvp/L112.06.out` | `EEUL.SL29.L112_06_extremal` |
| L112.07 | 21 | `assets/runs/cvp/L112.07.tg`, `recorded/cvp/L112.07.out` | `EEUL.SL29.L112_07_extremal` |
| L112.08 | 52 | `assets/runs/cvp/L112.08.tg`, `recorded/cvp/L112.08.out` | `EEUL.SL29.L112_08_extremal` |
| L112.09 | 83 | `assets/runs/cvp/L112.09.tg`, `recorded/cvp/L112.09.out` | `EEUL.SL29.L112_09_extremal` |
| L112.10 | 104 | `assets/runs/cvp/L112.10.tg`, `recorded/cvp/L112.10.out` | `EEUL.SL29.L112_10_extremal` |
| L112.11 | 127 | `assets/runs/cvp/L112.11.tg`, `recorded/cvp/L112.11.out` | `EEUL.SL29.L112_11_extremal` |
| L112.12 | 176 | `assets/runs/cvp/L112.12.tg`, `recorded/cvp/L112.12.out` | `EEUL.SL29.L112_12_extremal` |
| L112.13 | 20 | `assets/runs/cvp/L112.13.tg`, `recorded/cvp/L112.13.out` | `EEUL.SL29.L112_13_extremal` |
| L112.14 | 42 | `assets/runs/cvp/L112.14.tg`, `recorded/cvp/L112.14.out` | `EEUL.SL29.L112_14_extremal` |

The class numbers index the 231 classes of W_b²-pairs (Chapter 5). Inside the Lean development each lattice also has
a one-letter suffix (`lat_c`, …); [lean/README.md](../../lean/README.md) gives the correspondence.

Positive controls (not extremal), run in the same jobs as the recorded C runs: class 0 (`control-class0`, case (ii),
CVP hit of norm 120 at radius 120 on the 496th target), class 5 (case (ii), table lookup 116 + 116), class 210
(case (i), found in the table, b = 116). The re-run with enum-v2 adds a control in N mode and two case (i) controls at
radius 232 (`rerun/controls-v2/`).

**Files.** `inputs/` (what the binary read), `tables/reps.json`, `num/num.json`, `recorded/` (the recorded runs:
source, driver, checkpoints, progress files, logs, outputs, and `RECORD.json` with every job's command, times and
CPU time), `rerun/` (the same jobs repeated with `enum-v2/enum.c`), and the release assets: the recorded binary
`assets/enum/enum`, the T outputs `assets/runs/T116/T116-<j>of4.bin`, the C targets `assets/runs/cvp/*.tg`, and the
per-lattice data `assets/lattices/L112.XX.{lat,tau}.json` from which `lean/tools/gen_data.py` writes the Lean data.
The checks named below are parts of `code/verify/v5_wb2_links.py`: K1–K3 (tables), L1–L8 (inputs), bounds.

**Setting.** B₀ = ℤ⁵⁶ with the even form b (det 29⁴⁸), M′ = 29·B₀^# with basis NN, cls : B₀ → F₂₉⁸, x ↦ x·P₀ mod 29, kernel M′.
Each L ⊂ ι(B₀ ⊕ B₀) with norm (b(x₁) + b(x₂))/29, so L is extremal iff no nonzero (x₁, x₂) ∈ L has b(x₁) + b(x₂) ≤ 232.
Lean: `EEUL.SL29.lat_extremal` (kernel) derives `IsExtremal Gram` from `checkLat common D = true` and the five hypotheses
below. The reduction (Lemma 5.7) is `EEUL.SL29.no_short` / `side_core`. In the
hypotheses, `qnorm Bm x` = b(x), `GNm` = NN·b·NNᵀ, `common.reps` = the 806 orbit representatives with their table minima,
`part D k s` = the partner data of representative k on side s.

## 1. The five enumeration hypotheses

### hN — M′ has no nonzero vector of b ≤ 232

| | |
|---|---|
| Lean | `hN : ∀ y : Fin 56 → ℤ, y ≠ 0 → 232 < qnorm GNm y`; turned into (B2) "x ∈ M′∖0 ⇒ b(x) > 232" by `B0.hM_of_N` (kernel, uses `ker_cls` and b(y·NN) = GN(y)) |
| Kind | **exhaustive** |
| Supplied by | `enum N inputs/Mprime.in 232` with `EEUL_GSO=gso-cvp.txt` (CPU 2 h 00 min); log `recorded/N232/N232.log` = `N: R=232 hit=-1 nodes=369294599836 secs=8480` |
| Check | (1) L2: the first matrix of the file the binary read equals Lean `B0.GNL` and `NumData.GNL`, and GN = NN·b·NNᵀ. L3: the GSO file is the Lean-embedded string, exact doubles. L6: the log line reads the intended GSO and says `hit=-1`. (2) Lean `N232_path` (`num_N`, native): on the path of every y with GN(y) ≤ 232, every computed partial sum is < 232.5. (3) Theorem A.6 of the appendix (hand proof): with (2), every such y ≠ 0 (sign chosen by the top-index rule) is visited and tested exactly, so `hit=-1` implies hN. (4) Lemma A.10 and the bounds after it: the 128-bit leaf arithmetic cannot overflow (\|s\| < 2²⁷). |
| Expected | `hit=-1`. Since GN ∈ 29·(even), the next possible value is 290 (not needed for the proof) |
| Trusted | completeness of the enumeration tree (appendix §A.3, hand proof, not formalised); compiler and FP model [A1]; glibc [A2]; OS/hardware; Lean compiler for `num_N` |
| Status | recorded run: one job; its log is one line, with no progress file or checkpoint. Repeated with enum-v2 (`rerun/N232/`): `hit=-1` with the same node count. Positive controls in N mode (enum-v2 and the recorded binary, `rerun/controls-*/`): on M″ = M′ + ℤx for a vector x of B₀ of norm 98, a hit at radius 232 (the first, of norm 182) and at radius 98, none at radius 97 |

### hT1 — every class of norm ≤ 116 moves to a representative

| | |
|---|---|
| Lean | `hT1 : ∀ x, cls x ≠ 0 → qnorm Bm x ≤ 116 → ∃ w k, k < 806 ∧ cls (actW w x) = repC k` |
| Kind | **exhaustive** (which classes occur) + finite computation on the table (orbits) |
| Supplied by | `enum T inputs/T116.in … 116 8 j 4` for j = 0..3 with `EEUL_GSO=gso-T116.txt` (CPU 36.8 h); `assets/runs/T116/T116-<j>of4.bin` (records `(code ≪ 8) \| norm`, 9,293,340 in total, one per ±-pair); merged into the class table, from which `tables/reps.json` and the lattice files were exported |
| Check | (1) `B0.T_link` (kernel): every x ∈ B₀ is y·Um, with b(x) = GT(y) and cls x = y·Pr mod 29, for the GT, Pr of `T116.in` (L1: the file equals Lean `B0.GTL`, `B0.PrL`). (2) Lean `T116_path` (`num_T`, native) + Theorem A.6 and Lemmas A.5, A.7, A.9 of the appendix: the union of the four `.bin` files is exactly {(code(y), GT(y)) : y ≠ 0, GT(y) ≤ 116, top-index nonzero coordinate > 0}. (3) K1: the class table rebuilt from the four `.bin` (adding −code) has 18,513,600 classes, min 98, class 0 absent K2: BFS from the 806 representatives of `reps.json` under the class matrices A₁, A₂ of `b0.json` (the matrices Lean uses) reaches every class of the table exactly once, the table is closed under A₁, A₂, and gives 806 orbits. K2W: a tree on the whole table with checked edges d → d·A_g, rooted at the representatives, gives for every class c a path c → c·A_{g₁}·… → repC k, that is, a word w with `clsW w c = repC k`; then `cls_actW` (kernel) gives `cls (actW w x) = repC k` |
| Expected | K1–K2 PASS; 806 orbits |
| Trusted | as hN for the T run (completeness of the tree, prefix split, FP model, glibc, compiler); numpy for K1–K2 |
| Status | recorded run: 4 parts finished, no restart, equal prefix totals (654,262). Repeated with enum-v2 (`rerun/T116/`): the four outputs have the sha256 of the recorded ones and the same node counts. The words are derived by K2W, not stored |

### hT2 — lower bound in each representative class

| | |
|---|---|
| Lean | `hT2 : ∀ k < 806, ∀ x, cls x = repC k → repTm k ≤ qnorm Bm x` |
| Kind | **exhaustive** (a minimum over a class is a statement about all its vectors) |
| Supplied by | same T run; `repTm k` = minimum of the table over the class of representative k (`reps.json`, values 98–116) |
| Check | K1 (table = run output), K2 (`repTm k` = table minimum of rep k, which is the smallest code of its orbit). Then: if b(x) ≤ 116, the vector y (or −y) is in the `.bin` files by (2) of hT1, so the table minimum is ≤ b(x); if b(x) > 116 ≥ repTm k the bound holds trivially |
| Expected | K1–K2 PASS |
| Trusted | as hT1. The table holds no vectors, so the minima are not certificates: an upper-bound witness is not needed, and the lower bound depends only on completeness |
| Status | as hT1 |

### hT3 — partner data

| | |
|---|---|
| Lean | `hT3 : ∀ k < 806, ∀ s ∈ {1, 2}, (state = 0 → ∀ x, cls x = partnerC → value ≤ qnorm Bm x) ∧ (state = 1 → ∀ x, cls x = partnerC → 116 < qnorm Bm x)` with partnerC = repC k · Φ (s = 1) or · Ψ (s = 2) |
| Kind | **exhaustive** (state 0 and state 1 both say "for all vectors of the class") |
| Supplied by | same T run (table membership); partner data in `assets/lattices/L112.XX.lat.json` (exported from the merged table) |
| Check | K3: for every representative and side, the partner class computed from Φ/Ψ of the lattice file is nonzero; state 0 ⇒ the class is in the rebuilt table with exactly that value; state 1 ⇒ the class is **not** in the table and 232 − m₁ < 118; state 2 ⇒ not in the table, radius of the assigned target ≥ 232 − m₁, and the stored word maps the partner class to cls(t_target). Counts over the 12 lattices: state 0: 0, state 1: 6,912, state 2: 12,432. Then state 1 holds because a class absent from the complete table has no vector of b ≤ 116. The arithmetic of the states (sums > 232, radii, words) is also checked by `checkLat` (C5, native) |
| Expected | K3 PASS for all 12 |
| Trusted | as hT1. **State 1 depends on the completeness of the T table**  |
| Status | as hT1 |

### hC — the CVP targets outside the table are empty

| | |
|---|---|
| Lean | `hC : ∀ i < #targets, ∀ y, r_i < qnorm Bm (t_i + y·NN)` |
| Kind | **exhaustive** (one complete closest-vector enumeration per target) |
| Supplied by | `recorded/enum/2026-10-22-sl29-verify-a.py decide` calling `enum C inputs/Mprime.in <tg> <out> <json>` with `EEUL_GSO=gso-cvp.txt` (CPU 11.85 h, the control included); 12,426 targets in 12 files, radii 118–134; outputs `recorded/cvp/L112.XX.out` |
| Check | (1) L2: the input file has N = Lean `B0.NNL`, b = Lean `B0.bL`. L5: every `.tg` line has 2 + 56 + 56 tokens, plain decimals; every `.out` has as many lines as targets, 5 fields, the same (key, radius) line by line, and hit = −1 on every line (12,426 lines). (2) L7: the multiset of (radius, integer target, decimal strings) in the `.tg` files equals the Lean data `lat_*.targets` with `taus_*`. (3) Lean `L112*_cvp_path` (`num_C`, `tau_*`, native): for every y with b(t_i + y·NN) ≤ r_i, every computed partial sum on its path is < r_i + 1/2, given that the doubles τ̃ were read from those strings with error ≤ u\|s\| + η. (4) Theorem A.6 (C mode, no sign rule) and Lemma A.9: hit = −1 implies hC(i). (5) Lemma A.10: \|x_j\| ≤ 149,600 before the cast to `long long`, \|s\| < 2⁴⁸ |
| Expected | hit = −1 on all 12,426 lines |
| Trusted | completeness of the tree, FP model, glibc `strtod`, compiler, OS; Lean compiler for `num_C`/`tau_*` |
| Status | recorded run: one job per lattice group, no resume; the progress files say `running` because mode C of the recorded binary never writes a final state, so completion rests on the line counts above. Repeated with enum-v2 (`rerun/C/`), which writes a completion mark: on every line of every file, the control included, key, radius, hit and node count equal the recorded run. Case (i) controls at radius 232: `rerun/controls-*/` |

## 2. Data identities and witnesses (no enumeration)

| item | statement | kind | check | status |
|---|---|---|---|---|
| B₀ facts | b even, b(x g) = b(x) and cls(x g) = cls(x)·A_g for the generators, cls x = 0 ⇒ x ∈ M′ = ℤ⁵⁶·NN, GN = NN b NNᵀ, T_link | witness | `lean/EEUL/SL29/B0.lean` from `b0.json` | proved (kernel) |
| frame and Gram | X₁ b X₁ᵀ + X₂ b X₂ᵀ = 29·Gram (C1); Gram symmetric, even diagonal, Gram·H = I (C2) | witness | `checkLat` / `checkMat` | checked (native), `check_c` … `check_n` |
| S-invariance | X_i g = K_g X_i for both generators (C3) | witness | `checkMat` | checked (native) |
| glue Γ | X₂P₀ ≡ X₁P₀Φ, ΦΨ ≡ ΨΦ ≡ I mod 29 (C4); hence Γ is the graph of Φ and case (i) is empty | witness | `checkMat` | checked (native) |
| norm-10 vector | a vector of L of norm exactly 10 (C4′) | witness | `checkMat` | checked (native) |
| partner arithmetic | states, sums > 232, radii ≥ 232 − m₁, words to target classes (C5) | witness (given the table) | `checkPartners` | checked (native); dependency on the table: hT3 |
| Gram = public file | the Lean Gram equals `lattices/L112.XX/gram.txt` as integer matrices | witness | L8 | checked (script) |
| numerics of the error lemma | H < R + 1/2 for T, N and each of the 9 radius groups of C | witness (rational arithmetic on the GSO strings) | `num_T`, `num_N`, `num_C`, `tau_*`; kernel `NumSound`, `NumPath` | checked (native) + proved (kernel) |
| input files = Lean data | T116.in, Mprime.in, GSO strings, targets | witness | L1–L3, L5, L7 | checked (script) |

## 3. What remains outside Lean

1. **Completeness of the enumeration tree** (lazy centre update, zigzag order, sign rule, prefix split, restart, leaf test): hand proof in §A.3 of the appendix, not formalised and not yet reviewed by a person.
2. **The binary executes the model** (`PathOK`, `WtOK`, the reading of the decimal strings): compiler flags `-fno-fast-math -ffp-contract=off`; the disassembly contains no FMA instruction; glibc `strtod`/`llround` as specified (appendix §A.3, model and trust assumptions).
3. **The runs themselves**: their outputs are records of what the program printed. Hashes fix the files; they do not certify completeness.
4. **No integer overflow**: the part bounds of `v5_wb2_links.py` (exact rationals) bounds every visited node, not only genuine points.
5. Hypotheses that Lean takes as arguments stay assumptions even when `#print axioms` shows only the standard axioms and `native_decide`.
