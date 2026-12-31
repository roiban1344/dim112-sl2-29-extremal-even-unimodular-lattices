# Names of the lattices

`L112.k` (zero-padded) in file names and plain text, $L_{112}^{(k)}$ in formulas (`L_112^(k)` in the `NAME` field of `entry.toml`).

**Ordering rule.** Type W_a² before W_b² before U₁₁₂; within a type, |Aut| descending; then |C_Aut(S)| descending
(S = SL₂(29)); then the class index ascending.

| name | TeX | type | \|Aut\| | \|C_Aut(S)\| | family | index among the candidates |
|---|---|---|---|---|---|---|
| L112.01 | $L_{112}^{(1)}$ | W_a² | 1 169 280 | 48 | I | genus class 7 |
| L112.02 | $L_{112}^{(2)}$ | W_a² | 292 320 | 12 | I | genus class 1 |
| L112.03 | $L_{112}^{(3)}$ | W_b² | 48 720 | 4 | II | class 63 |
| L112.04 | $L_{112}^{(4)}$ | W_b² | 48 720 | 4 | II | class 66 |
| L112.05 | $L_{112}^{(5)}$ | W_b² | 48 720 | 4 | II | class 137 |
| L112.06 | $L_{112}^{(6)}$ | W_b² | 48 720 | 4 | II | class 139 |
| L112.07 | $L_{112}^{(7)}$ | W_b² | 48 720 | 2 | III | class 21 |
| L112.08 | $L_{112}^{(8)}$ | W_b² | 48 720 | 2 | III | class 52 |
| L112.09 | $L_{112}^{(9)}$ | W_b² | 48 720 | 2 | III | class 83 |
| L112.10 | $L_{112}^{(10)}$ | W_b² | 48 720 | 2 | III | class 104 |
| L112.11 | $L_{112}^{(11)}$ | W_b² | 48 720 | 2 | III | class 127 |
| L112.12 | $L_{112}^{(12)}$ | W_b² | 48 720 | 2 | III | class 176 |
| L112.13 | $L_{112}^{(13)}$ | W_b² | 24 360 | 2 | IV | class 20 |
| L112.14 | $L_{112}^{(14)}$ | W_b² | 24 360 | 2 | IV | class 42 |
| L112.15 | $L_{112}^{(15)}$ | U₁₁₂ | 24 360 | 2 | IV | candidate 18 (≅ 41) |

The families I–IV are those of [../README.md](../README.md). The last column is the index in
[../classification/](../classification/): the genus of eight classes of type W_a², the 231 classes of type W_b² and the 92 lattices of type U₁₁₂.
The type U₁₁₂ was treated in the basis of candidate 18: `L112.15/candidate-18-gram.txt` is the Gram matrix in it, and
`L112.15/candidate-18-isometry.txt` the isometry (checked by `check/check.py`).
