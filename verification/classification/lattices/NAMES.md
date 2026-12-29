# Names of the lattices

ASCII name `L112.k` (zero-padded; used for directory names, file names and plain text), written $L_{112}^{(k)}$ in
formulas (`L_112^(k)` in the `NAME` field of `entry.toml`). The letter names L112a–L112n and "candidate 18" were
provisional (October 2026) and are kept in the `aliases` field of each entry.

**Ordering rule.** Module type W_a² before W_b² before irreducible; within a type, |Aut| descending; then |C_Aut(S)|
descending (S = SL₂(29)); then the 29-adic class index ascending.

| name | TeX | provisional name | QS-module type | \|Aut\| | \|C_Aut(S)\| | group | research-side identifier |
|---|---|---|---|---|---|---|---|
| L112.01 | $L_{112}^{(1)}$ | L112a | W_a² | 1 169 280 | 48 | I | genus class 7 (= L₁₁₂ of the paper) |
| L112.02 | $L_{112}^{(2)}$ | L112b | W_a² | 292 320 | 12 | I | genus class 1 (X₁) |
| L112.03 | $L_{112}^{(3)}$ | L112g | W_b² | 48 720 | 4 | II | W_b² class 63 |
| L112.04 | $L_{112}^{(4)}$ | L112h | W_b² | 48 720 | 4 | II | W_b² class 66 |
| L112.05 | $L_{112}^{(5)}$ | L112l | W_b² | 48 720 | 4 | II | W_b² class 137 |
| L112.06 | $L_{112}^{(6)}$ | L112m | W_b² | 48 720 | 4 | II | W_b² class 139 |
| L112.07 | $L_{112}^{(7)}$ | L112d | W_b² | 48 720 | 2 | III | W_b² class 21 |
| L112.08 | $L_{112}^{(8)}$ | L112f | W_b² | 48 720 | 2 | III | W_b² class 52 |
| L112.09 | $L_{112}^{(9)}$ | L112i | W_b² | 48 720 | 2 | III | W_b² class 83 |
| L112.10 | $L_{112}^{(10)}$ | L112j | W_b² | 48 720 | 2 | III | W_b² class 104 |
| L112.11 | $L_{112}^{(11)}$ | L112k | W_b² | 48 720 | 2 | III | W_b² class 127 |
| L112.12 | $L_{112}^{(12)}$ | L112n | W_b² | 48 720 | 2 | III | W_b² class 176 |
| L112.13 | $L_{112}^{(13)}$ | L112c | W_b² | 24 360 | 2 | IV | W_b² class 20 |
| L112.14 | $L_{112}^{(14)}$ | L112e | W_b² | 24 360 | 2 | IV | W_b² class 42 |
| L112.15 | $L_{112}^{(15)}$ | candidate 18 | irreducible | ≥ 24 360 (open) | — | — | candidate 18 (≅ 41) |

Groups I–IV are those of [../README.md](../README.md): I = W_a²; II = C_Aut(S) = C₂ × C₂; III = the outer automorphism of
S is realized; IV = Aut = S. "W_b² class k" is the index among the 231 classes of 29-adic Lagrangian gluings of B0 ⊥ B0
(see [../construction/](../construction/)); "genus class k" is the index in the genus of eight classes of type W_a².
L112.15 is the only lattice whose extremality is still open (see [../STATUS.md](../STATUS.md)); its entry carries the Gram matrix, the generators of S and the ℤ[(1+√5)/2]-structure.

**Machine-readable form.** [names.tsv](names.tsv) (tab-separated) gives, for each lattice, the provisional name, the
research-side identifier, the file its `gram.txt` was taken from with that file's SHA-256, and the basis used in the
research computations: for L112.02 and L112.15 that basis differs from the one of `gram.txt`, and the entry carries
`research-gram.txt` with the isometry `isometry-research-basis.txt` (checked by `check/check.py`). Note that the
provisional letters are not in the order of the new numbers (for example L112c is L112.13 and L112e is L112.14).
