# Lean 4: extremality of L112.03–L112.14, given five enumeration facts

*Not reviewed by a person.*

This is a standalone Lean 4 project. For each of the twelve lattices of type $W_b^2$, L112.03–L112.14, it proves that
the public Gram matrix `lattices/L112.XX/gram.txt` is an extremal even unimodular lattice (minimum 10), **assuming five
facts that come from exhaustive enumerations**. Those five facts are hypotheses of the Lean theorems; they are not
proved here. The project also proves the floating-point error lemma (Lemma A.2 of
the appendix, [../paper/sections/appendix-enumeration.typ](../paper/sections/appendix-enumeration.typ)) and checks its numerical condition on the
actual inputs of the three enumeration runs.

It is the formal part of Theorem 5.8 ([../paper/sections/ch5-part2-extremality.typ](../paper/sections/ch5-part2-extremality.typ)): Lemma 5.7 (the reduction) and
Proposition 5.6 (the checks of each lattice's data). What each hypothesis is, and what supplies it, is in
[hypotheses.md](hypotheses.md). The link between hypotheses, runs and files is in
[../certificates/Wb2/theorem_code_map.md](../certificates/Wb2/theorem_code_map.md).

## Main theorems

| public | Lean suffix | W_b² class | extremality | Lemma A.2 for its CVP targets |
|---|---|---|---|---|
| L112.03 | `g` | 63 | `EEUL.SL29.L112_03_extremal` (= `L112g_extremal`) | `L112_03_cvp_path` (= `L112g_cvp_path`) |
| L112.04 | `h` | 66 | `L112_04_extremal` (= `L112h_extremal`) | `L112_04_cvp_path` |
| L112.05 | `l` | 137 | `L112_05_extremal` (= `L112l_extremal`) | `L112_05_cvp_path` |
| L112.06 | `m` | 139 | `L112_06_extremal` (= `L112m_extremal`) | `L112_06_cvp_path` |
| L112.07 | `d` | 21 | `L112_07_extremal` (= `L112d_extremal`) | `L112_07_cvp_path` |
| L112.08 | `f` | 52 | `L112_08_extremal` (= `L112f_extremal`) | `L112_08_cvp_path` |
| L112.09 | `i` | 83 | `L112_09_extremal` (= `L112i_extremal`) | `L112_09_cvp_path` |
| L112.10 | `j` | 104 | `L112_10_extremal` (= `L112j_extremal`) | `L112_10_cvp_path` |
| L112.11 | `k` | 127 | `L112_11_extremal` (= `L112k_extremal`) | `L112_11_cvp_path` |
| L112.12 | `n` | 176 | `L112_12_extremal` (= `L112n_extremal`) | `L112_12_cvp_path` |
| L112.13 | `c` | 20 | `L112_13_extremal` (= `L112c_extremal`) | `L112_13_cvp_path` |
| L112.14 | `e` | 42 | `L112_14_extremal` (= `L112e_extremal`) | `L112_14_cvp_path` |

The suffixes `c`–`n` are the identifiers used inside the Lean development; `L112_XX_…` is an alias with the public
name, and the table above is the correspondence. All theorems are in the namespace `EEUL.SL29`.

Further:

- `T116_path`, `N232_path`: Lemma A.2 for the T run (radius 116) and the N run (radius 232).
- `lat_extremal`: the reduction for any data `D` with `checkLat common D = true`; `side_core` its one-sided core;
  `no_short` (`EEUL/SL29/Reduction.lean`): the same reduction in abstract form, with classes, table and group action
  as arbitrary functions (no data, no Mathlib).
- `lemmaC` (`EEUL/SL29/LemmaC.lean`): Lemma A.2 in general form; `T_path`, `N_path`, `C_path` (`EEUL/SL29/NumPath.lean`):
  its specialization to the three runs, with the results of the numerical checks as hypotheses.

The conclusion `IsExtremal (ofRowsR 112 112 lat_g.Gram)` uses the definitions of [EEUL/Defs.lean](EEUL/Defs.lean)
(definitions only, no proofs): symmetric and positive definite, even, unimodular ($L = L^\#$, stated through
homomorphisms to $\mathbb{Z}$), and minimum exactly $2\lfloor 112/24\rfloor + 2 = 10$.

The type of every main theorem and its `#print axioms` output are recorded in [axioms.txt](axioms.txt) (produced by
[Axioms.lean](Axioms.lean)). The theorems that use no `native_decide` depend on `propext`,
`Classical.choice`, `Quot.sound` only. Each `L112_XX_extremal` depends in addition on the one axiom of its own check
(`EEULFast.SL29.check_<suffix>._native.native_decide.ax_1_1`), `T116_path` and `N232_path` on that of `num_T` or
`num_N`, and each `L112_XX_cvp_path` on those of `num_C` and `tau_<suffix>`; no theorem depends on the check of another
lattice. In this version of Lean, `native_decide` adds such an axiom for each check instead of using `Lean.ofReduceBool`.

## Connection with the public Gram matrices

For each of the twelve lattices the Lean data **is** the public Gram matrix: `tools/gen_data.py` writes `Gram_<c>`
from the integers of `lattices/L112.XX/gram.txt` (after checking its sha256 against `lattices/L112.XX/entry.toml`), and
stops unless the `Gram` field of the certificate file `L112.XX.lat.json` has exactly the same integers. All twelve
agree, so no basis change is involved: the basis of the Lean theorem is the basis of `gram.txt` (the LLL-reduced basis
of the `gram.txt` header). The frame matrices $X_1, X_2$ of the certificate data are given in this basis, and
`checkLat` verifies $X_1 b X_1^\top + X_2 b X_2^\top = 29\,\mathrm{Gram}$ for this very matrix.

L112.01 and L112.02 have no theorem here; see [hypotheses.md](hypotheses.md), §6.

## Build

Requirements: [elan](https://github.com/leanprover/elan) (it installs the toolchain of `lean-toolchain`,
`leanprover/lean4:v4.34.1`), Mathlib `v4.34.1` (pinned in `lake-manifest.json`, commit `d13f23b7…`; the prebuilt
cache is downloaded by `lake exe cache get`, so the first build needs network access), Python 3 (standard library
only) and about 7 GB of free memory. No separate C compiler is needed: the toolchain ships one.

The per-lattice data (12 modules of about 1.75 MB and 12 of about 1.08 MB, 34 MB in total) are not in git. They are
generated from the release assets `certificates/Wb2/assets/lattices/L112.XX.lat.json` and `L112.XX.tau.json` (19.3 MB,
sha256 in `certificates/Wb2/assets.SHA256SUMS`), which must be put into that directory first.

```
cd lean
bash tools/build.sh        # generates the data, fetches the Mathlib cache, builds module by module, writes axioms.txt
```

`tools/build.sh` runs `python3 tools/gen_data.py`, `lake exe cache get`, then `lake build <module>` for one module at a
time (a per-lattice module needs about 3.4 GB of memory to compile and the `native_decide` modules up to about 6.5 GB;
`lake build` alone would compile several at once), then `lake build` and
`lake env lean Axioms.lean > axioms.txt`. It can be restarted; finished modules are skipped. On an Intel Core Ultra 9
288V (8 cores), with the Mathlib cache in place, the modules took about 20 minutes in total, built one at a time.
[axioms.txt](axioms.txt) is the output of such a complete build of this directory.

`gen_data.py` also rewrites the generated files that are in git (`EEUL/SL29/B0Data.lean`, `EEUL/SL29/B0Checks/`,
`EEULFastData/SL29Common.lean`, `SL29NumData.lean`, `NativeSL29*.lean`, `EEUL/Native/*.lean`); after a run,
`git status lean/` should show no change.

## Files

| path | content |
|---|---|
| `EEUL/Defs.lean` | the definitions in the statements (`IsExtremal`, `IsEvenUnimodular`, `qnorm`, …) |
| `EEUL.lean`, `EEULFast.lean`, `EEULFastData.lean`, `lakefile.toml` | the root modules of the three libraries and the Lake configuration |
| `EEUL/Lattice/*.lean` | row-wise matrix checks and their soundness |
| `EEUL/SL29/Reduction.lean` | `no_short`: the reduction in abstract form |
| `EEUL/SL29/B0.lean`, `B0Data.lean`, `EEUL/SL29/B0Checks/*.lean` | facts about $B_0$ ($b$ even, invariance, the class map, $\ker \mathrm{cls} = M'$, the link with the enumerator's inputs), kernel-checked row by row |
| `EEUL/SL29/ModCheck*.lean`, `ListMat.lean`, `LatSound.lean`, `CommonEq.lean` | soundness of the per-lattice checker |
| `EEUL/SL29/LatExtremal.lean` | `side_core`, `lat_extremal` |
| `EEUL/SL29/FormBound.lean`, `SumBound.lean`, `FloatBound.lean`, `LemmaC.lean` | Lemma A.2 (general form) |
| `EEUL/SL29/NumSound.lean`, `NumPath.lean` | soundness of the numerical checker; `T_path`, `N_path`, `C_path` |
| `EEULFast/SL29Check.lean`, `SL29Num.lean` | the checkers run by `native_decide` (no Mathlib) |
| `EEULFastData/` | their data (generated); `NativeSL29.lean`, `NativeSL29Num.lean`: the `native_decide` theorems |
| `EEUL/Native/SL29.lean`, `SL29Num.lean` | the main theorems (generated) |
| `Axioms.lean` | prints the types and axioms of the main theorems; `tools/build.sh` writes its output to `axioms.txt` |
| `tools/gen_data.py`, `tools/build.sh` | data generator and build script |
| `hypotheses.md` | the hypotheses not discharged in Lean, the trust in `native_decide`, the boundary with the enumeration |

The generated files are produced from the certificate data by `tools/gen_data.py`.
