# Hypotheses that Lean does not discharge

*Not reviewed by a person.*

The theorems of this project are conditional. `#print axioms` (recorded in [axioms.txt](axioms.txt)) lists only the
axioms a proof uses. A hypothesis of a theorem is an argument, not an axiom, so it never shows up there. This file
lists every such argument of the main theorems, says what is supposed to supply it, and how much that supply has been
checked. How each hypothesis is linked to its run, file and check is in
[../certificates/Wb2/theorem_code_map.md](../certificates/Wb2/theorem_code_map.md).

Notation: `Bm` is the Gram matrix `b` of $B_0 = \mathbb{Z}^{56}$, `qnorm Bm x` $= b(x)$, `cls x` $= x P_0 \bmod 29$, `NNm`
is the basis `NN` of $M' = \ker(\mathrm{cls})$, `GNm` $= NN\, b\, NN^\top$, `GTm` is the Gram matrix of `T116.in`,
`common.reps` are the 806 orbit representatives with their table minima `repTm k`, and `lat_c`, …, `lat_n` are the
per-lattice data (Lean suffix ↔ public name: see the table in [README.md](README.md)).

## 1. The five enumeration facts: arguments of `L112_XX_extremal`

Each theorem `EEUL.SL29.L112_XX_extremal` (XX = 03, …, 14) has exactly these five hypotheses. The first three are the
same for all twelve lattices; `hT3` and `hC` mention the data of the lattice (its partner list and its CVP targets).

| name | statement in Lean | in words | supplied by | kind |
|---|---|---|---|---|
| `hN` | `∀ y ≠ 0, 232 < qnorm GNm y` | $M'$ has no nonzero vector with $b \le 232$ | `enum N` on `certificates/Wb2/inputs/Mprime.in`, radius 232; log `hit=-1` | exhaustive |
| `hT1` | `∀ x, cls x ≠ 0 → qnorm Bm x ≤ 116 → ∃ w k, k < 806 ∧ cls (actW w x) = repC k` | every class with a vector of $b \le 116$ moves to a representative | `enum T` on `T116.in`, radius 116 (four parts), merged into the class table; orbits by BFS under $A_1, A_2$ | exhaustive (which classes occur) + finite computation on the table |
| `hT2` | `∀ k < 806, ∀ x, cls x = repC k → repTm k ≤ qnorm Bm x` | the table minimum is a lower bound on the class of each representative | the same T run | exhaustive |
| `hT3` | for each representative `k` and side `s ∈ {1, 2}`: state 0 ⇒ every `x` in the partner class has `value ≤ b(x)`; state 1 ⇒ every such `x` has `116 < b(x)` | the partner data of the lattice are lower bounds | the same T run (state 0: the value in the table; state 1: the class is absent from the complete table) | exhaustive |
| `hC` | `∀ i < #targets, ∀ y, r_i < qnorm Bm (t_i + y·NN)` | each CVP target coset has no vector within its radius | `enum C` on `Mprime.in`, one complete closest-vector search per target; 12,426 targets, every output line `hit = -1` | exhaustive |

None of the five is proved in Lean. Each one is a statement "for all integer vectors" and comes from a complete
enumeration by a C program (`certificates/Wb2/recorded/enum/2026-10-22-sl29-enum.c`). Lean does not see the program, its
output, or the run. What turns a run into one of these hypotheses:

1. Lemma A.2 (floating-point error lemma) on the actual inputs: **in Lean**, see §2. It shows that the computed partial
   sums on the path of every genuine point stay below $R + 1/2$, given the model hypotheses of §2.
2. That the enumerator visits every point whose path stays below that bound (completeness of the enumeration tree: lazy
   center update, zigzag order, sign rule, prefix split, restart, leaf test): **hand proof**, §A.3 of
   [../paper/sections/appendix-enumeration.typ](../paper/sections/appendix-enumeration.typ). Not formalized, not reviewed by a person.
3. That every point found is tested exactly and the integer arithmetic does not overflow: hand proof (Lemma A.10) and
   the part bounds of `code/verify/v5_wb2_links.py` (exact rationals).
4. That the files the program read are the data Lean uses: `code/verify/v5_wb2_links.py`, parts inputs (Gram
   matrices, class matrix, GSO strings, target files, the Gram matrix of each lattice) and tables (the class table, the
   806 orbits and a word for every class rebuilt from the four T outputs; the partner states of every lattice).
5. That the runs happened as recorded: the run records in `certificates/Wb2/recorded/` and the release assets. They record
   what the program printed; hashes fix which files were used, not that a run was complete.

Status: every run was repeated with a corrected enumerator on the same machine, with equal outputs, and positive
controls for the N mode and for case (i) closest-vector searches at radius 232 found what they had to find
(`certificates/Wb2/rerun/`). As long as item 2 is not reviewed, the extremality of L112.03–L112.14 is labeled
**computed**, not computer-assisted proof.

## 2. Arguments of the Lemma A.2 theorems: `T116_path`, `N232_path`, `L112_XX_cvp_path`

These theorems say: for a point `y` of true norm at most the radius $R$, every computed partial sum `X.ℓ k` on its
path is $< R + 1/2$. Their arguments, besides `y` and the norm bound `hy`:

| name | meaning | supplied by |
|---|---|---|
| `X : Run`, `hX : PathOK …` | the values computed by the enumerator along the path of `y` (the "virtual run") satisfy the IEEE 754 rounding model: every operation of the center and partial-sum recursion is within relative error `u` $= 2^{-53}$ plus absolute error `η` $= 2^{-1075}$ of its exact value (binary64), as the program performs them | the compiled binary executes the model: compiled with `-fno-fast-math -ffp-contract=off`; the disassembly has no FMA instruction; the x87 long double and glibc as specified (appendix §A.3, "model and trust assumptions"). Not checked in Lean |
| `hw0 : ∀ k, X.what k = 0` (T, N) | in modes T and N the target is 0 | the program (no target in these modes) |
| `W : WtRun`, `hW : WtOK …` (C) | the values computed when the program forms the projected target (the long-double sums $\hat w_k$) satisfy the rounding model with $u_L = 2^{-64}$, $\eta_L$ | as for `PathOK` |
| `τt`, `hτt` (C) | the doubles $\tilde\tau_j$ that the program read from the decimal strings of the target file satisfy $\lvert\tilde\tau_j - s_j\rvert \le u\lvert s_j\rvert + \eta$, where $s_j$ is the exact rational value of the decimal string (`sDec`) | glibc `strtod` rounds correctly to nearest. Not checked in Lean. That the strings in Lean are those of the target files: `code/verify/v5_wb2_links.py` (L5, and L7: the `.tg` files against the per-lattice data) |

The numerical condition $H < R + 1/2$ itself is not a hypothesis: it is checked by `native_decide` in exact rational
arithmetic (`num_T`, `num_N`, `num_C`, `tau_*`) from the GSO strings and target strings embedded in Lean, and turned
into the path bound by kernel proofs (`NumSound.lean`, `NumPath.lean`). Positive definiteness of the GSO Gram matrix
is proved from an exact LDL decomposition.

The two families of theorems are not combined in Lean. `L112_XX_extremal` takes `hN`, `hT1`–`hT3`, `hC` as plain
hypotheses; the path theorems are one ingredient (item 1 of §1) of the argument that supplies them, and the other
ingredients are outside Lean.

## 3. Readings that are outside Lean

- **Decimal strings of the targets** (`hτt`): see §2.
- **The GSO strings** (`gso-T116.txt`, `gso-cvp.txt`): Lean parses the hexadecimal floating-point strings exactly
  (`parseAll`), and `tools/gen_data.py` stops unless the strings in `certificates/Wb2/num/num.json` equal the two
  files byte for byte. That the program read the same files is checked by `code/verify/v5_wb2_links.py` (L3, L6).
- **Integer data** (`b0.json`, `reps.json`, `num.json`, the per-lattice `.lat.json`, `.tau.json`, `gram.txt`): written
  into Lean literals by `tools/gen_data.py`, after checking the sha256 of every input against
  the repository's `SHA256SUMS`, `certificates/Wb2/assets.SHA256SUMS` and `lattices/L112.XX/entry.toml`. The script is
  trusted to copy integers faithfully (it is about 400 lines of plain Python, no dependencies). Every integer
  identity about these data (frame, Gram, symmetry, unimodularity, invariance, glue, the norm-10 vector, the partner
  arithmetic) is then checked inside Lean, so a wrong copy would make a check fail, not prove a false statement about
  the published Gram matrix; the risk is limited to the data not being the ones the enumeration runs used, which is
  what `code/verify/v5_wb2_links.py` (L1–L3, L7, L8) addresses.

## 4. Trust in `native_decide`

`native_decide` proves `f data = true` by compiling `f` and the data to machine code and running it; the kernel accepts
the result through an axiom added for that check, `<check>._native.native_decide.ax_1_1` (in older versions of Lean,
`Lean.ofReduceBool`). A theorem that depends on it trusts the Lean compiler, the
generated C code, the C compiler that builds the shared libraries (`precompileModules`), and the runtime, in addition
to the kernel. Where it is used:

- `EEULFast.SL29.check_c`, …, `check_n`: the per-lattice checks C1–C5 of `checkLat` (frame and Gram identity
  $X_1 b X_1^\top + X_2 b X_2^\top = 29\,\mathrm{Gram}$, symmetry, even diagonal, $\mathrm{Gram}\cdot H = I$, invariance
  under both generators, glue modulo 29, the norm-10 vector, the partner arithmetic). Deliberately corrupted data were
  rejected when the checks were written.
- `EEULFast.SL29Num.num_fp`, `num_T`, `num_N`, `num_C`, `tau_c`, …, `tau_n`: the numerical condition of Lemma A.2.

Not dependent on `native_decide` (kernel only, `propext`, `Classical.choice`, `Quot.sound`): the reduction
(`no_short`, `side_core`, `lat_extremal` with the check result as a hypothesis), the facts about $B_0$ (`B0.lean`,
proved with `decide +kernel` row by row), and Lemma A.2 in general form (`lemmaC`, `T_path`, `N_path`, `C_path` with the
check results as hypotheses). [axioms.txt](axioms.txt) shows this split theorem by theorem.

## 5. The boundary with the external enumeration

Lean proves: *if* the five facts hold, *then* the public Gram matrix of each of L112.03–L112.14 is extremal
(`IsExtremal` in `EEUL/Defs.lean`: positive definite, even, unimodular in the sense $L = L^\#$, with a vector of norm
10 and no nonzero vector of norm $< 10$). Lean also proves that, on the actual GSO data and targets, the
floating-point recursion of the enumerator cannot cut the path of a genuine point, *if* the binary follows the
rounding model. Lean does not prove that the enumeration tree is complete, that the binary follows the model, or that
the runs happened and printed what the records say. Those are §1 items 2–5 and §2.

## 6. What "the twelve (and the fourteen) are on equal footing" means

- **The twelve $W_b^2$ lattices L112.03–L112.14.** All twelve theorems have the same form: the same reduction
  `lat_extremal`, the same checker `checkLat`, the same three common hypotheses `hN`, `hT1`, `hT2`, and the same kind of
  per-lattice hypotheses `hT3`, `hC`, supplied by the same T and N runs and by one C run per lattice. The conclusion of
  each is about its public Gram matrix, entry for entry. In this sense no lattice of the twelve is treated differently.
  It does not mean that the facts are proved: they are hypotheses for all twelve alike.
- **L112.01 and L112.02 are not on the same footing in Lean.** The classification lists fourteen extremal lattices
  L112.01–L112.14, but the evidence for each is of a different kind:
  - L112.01 ($= L_{112}$): its extremality is the computer-assisted proof of the first repository
    ([roiban1344/112-dimensional-extremal-even-unimodular-lattice](https://github.com/roiban1344/112-dimensional-extremal-even-unimodular-lattice),
    tag `v2026-10-19.1`), with its own Lean development. Its Gram matrix is byte-identical to
    `lattices/L112.01/gram.txt` (`lattices/L112.01/entry.toml`). That development is not part of this project.
  - L112.02: there is **no Lean theorem**. Its minimum 10 is established by a separate computation (`lattices/L112.02/entry.toml`):
    integer arithmetic and an interval-arithmetic enumeration,
    in a proof style that differs from the $W_b^2$ one (two lattices glued modulo 2, collision types with
    certificates). An abstract Lean version of that deduction has not been written.

## 7. Not done in this project

- A Lean bridge for L112.01 (the first repository's theorem restated for `lattices/L112.01/gram.txt`): not included.
- An abstract Lean version of the L112.02 deduction: not written.
- The five facts, the completeness of the enumeration tree and the execution model: outside Lean (§1, §2).
