# Classification: every candidate and its disposition

$S = \mathrm{SL}_2(29)$ acting on an even unimodular lattice $L$ of rank 112 (kernel in $\{\pm1\}$). By the paper, $V = L\otimes\mathbb{Q}$ is one of twelve $\mathbb{Q}S$-modules.
This directory lists, for each module type, the finitely many candidate lattices that the proofs leave, and gives each one
a disposition backed by integer data:

- **excluded** — an explicit vector $w \ne 0$ with $wGw^T \le 8$ in the candidate's own Gram matrix $G$;
- **extremal** — the candidate is one of L112.01–L112.15 (by an integral isometry to `lattices/L112.kk/gram.txt`, or as
  the same lattice in the coordinates of [../construction/W_b2/](../construction/W_b2/)). That these have minimum 10 is
  proved elsewhere (see [../README.md](../README.md));
- **isometric** — an integral matrix $U$, $\det U=\pm1$, carries it onto a kept candidate of the same branch;
- the types without a candidate list are excluded by the cited argument (`types.tsv`).

`python3 classification/check.py [-j JOBS]` (Python 3.11+, standard library only, exact integers; about 40 s with 8
processes, about 2 min with `-j 1`) checks all of this, runs four negative controls (a wrong pair for an isometry, the
identity between 18 and 41, an untransported witness, a perturbed Gram matrix — each must fail), and ends with the line
`ALL CANDIDATES ACCOUNTED FOR`.

**What is counted.** In each branch the index numbers the candidates. A "class" is an isomorphism class of
$\mathbb{Z}S$-lattices, i.e. of pairs $(L, S)$ up to $S$-equivariant isometry. Two classes can be the same lattice once
the action is forgotten: twisting by the outer automorphism of $S$ gives an isometric lattice with a different action.
That is why 18 $W_b^2$ classes give 12 lattices and the two $U_{112}$ classes 18 and 41 give one. **Not checked here:**
that the lists are complete (proved in the paper; the computed part for type $U_{112}$ is
[`../check/u112/candidates.py`](../check/u112/candidates.py)), that distinct indices are distinct classes, and the extremality of the kept lattices (certificates elsewhere).
How each witness was found (fixed-sublattice enumeration, section sieve, closest-vector search, lattice sieving) does not
matter: each one is re-checked here in integers; a vector found by sieving is evidence of non-extremality only through
this integer check, and the absence of a vector found by any search is not a proof of anything.

| type | branch | candidates | excluded | remaining | reason / reference in the paper |
|---|---|---:|---:|---|---|
| $W_a^2$ | `Wa2/` | 8 classes | 6 | 2: L112.01, L112.02 | genus of Hermitian lattices (the L112.01 package); vectors of norm 6–8 |
| $W_b^2$ | `Wb2/` | 231 classes | 213 | 18 classes = 12 lattices L112.03–L112.14 | Lagrangian orbits; 6 classes are outer twists of 6 others |
| $U_{112}$ | `U112/` | 92 classes | 90 | 2 classes = 1 lattice L112.15 | Theorem 7.6: 64 fixed-sublattice vectors, 13 sieve vectors and their 13 transports; 41 ≅ 18 |
| $R_{28}^4$ | `other/` | 2 classes | 2 | 0 | Proposition 3.12(1): vectors of norm 4, 8 |
| $P_{56}^2$ | `other/` | 2 classes | 2 | 0 | Proposition 3.12(2): vectors of norm 8 |
| $W_b\oplus R_{28}^2$ | `other/` | 1 class (U_r, 2 representatives) | all | 0 | Proposition 3.14: $L$ splits ($\min\le6$) or $L\supset\sqrt2\,U_r$; $U_r$ has vectors of norm 4 |
| $W_a\oplus P_{56}$, $W_a\oplus R_{28}^2$, $W_b\oplus P_{56}$, $R_{28}^2\oplus P_{56}$ | — | — | all | 0 | Proposition 3.4: $L = L_1\perp L_2$ of rank 56, $\min\le6$ |
| $W_a\oplus W_b$ | — | — | all | 0 | Proposition 3.13: only orthogonal sums, $\min\le6$ |
| $P_{112}$ | — | — | — | 0 | Proposition 3.15: no unimodular lattice at all |

In $U_{112}$: $64 + 2\cdot13 = 90$ excluded; 18 and 41 are one lattice. Total of kept lattices: 15 = L112.01–L112.15.

## Files

All matrices are integer text, one row per line, `#` lines are comments; `.gz` files are gzip (read with Python's
`gzip`). Vectors are rows, matrices act on the right; a Gram matrix $G$ has the basis vectors as its index.
`SHA256SUMS` fixes every data file. `types.tsv` lists the twelve types. `isometries.tsv` lists each of the 22 stored
isometries once, with its direction and the SHA-256 of both Gram matrices (of their canonical text: rows of
space-separated integers, each ending in a newline; for $W_b^2$ the rebuilt Gram matrix).

`<branch>/candidates.tsv` (tab-separated): `id` (`Wa2:3`, `Wb2:63`, `U112:18`, `other:…` — the prefix names the branch),
`index`, `type`, `disposition` (`excluded` / `extremal` / `isometric`), `target` (L112.kk or the
id of the kept candidate), `gram`, `witness` (file holding the witness), `isometry` with `isometry_from`, `isometry_to`
(the file's matrix $U$ satisfies $U\,G(\text{from})\,U^T = G(\text{to})$), `note` (how the witness was found).

**`Wa2/`** — `gram/class-j.txt.gz`: Gram matrix of genus class $j$. `witnesses.tsv`: one vector per excluded class
(classes 3, 4, 5: norm 8; 0, 2, 6: norm 6, in 16-dimensional fixed lattices). `fixed/class-j.txt.gz`: for the latter, the
automorphism `@h`, the basis `@K` of its fixed lattice, `@v` and `@w` $= vK$. `isometry/class-1-L112.02.txt.gz`,
`class-7-L112.01.txt.gz`: $A$ with $A\,G_{\texttt{L112.0k}}\,A^T = G_{\text{class}}$.

**`Wb2/`** — `lagrangians.txt.gz`: for each class `@class k` the $48\times112$ reduced row echelon form $R$ over
$\mathbb{F}_{29}$ (entries $0..28$) of $L/(B_0\perp B_0) \subset \tfrac1{29}\mathbb{Z}^{112}/\mathbb{Z}^{112}$, in the
coordinates of $B_0\perp B_0$ with $B_0$ = [../construction/W_b2/base-gram.txt](../construction/W_b2/base-gram.txt).
**Basis of $L$** (the Hermite normal form): for each column $c = 0..111$ in order, the row of $R$ with
pivot $c$ divided by 29 if $c$ is a pivot column, else the unit vector $e_c$. So $G = Z\,(b\oplus b)\,Z^T/841$ with $Z$
the integer matrix of those rows times 29. The checker also checks that $R$ is stable under $g\oplus g$ for the two
generators $g$ of $S$ in `construction/W_b2/base-S.txt`. `witnesses.tsv`: coordinates in this basis.
`isometry/class-aaa-ccc.txt.gz`: $U$ with $U G_c U^T = G_a$.

**`U112/`** — `gram/cand-ii.txt.gz`: Gram matrix of candidate $i$ ($= L_i s_i G_0 L_i^T$). `fixed/cand-ii.txt.gz`: for the 64 candidates excluded in a
fixed sublattice, the automorphism `@h` $= gu$ ($g\in S$, $u$ a norm-one unit of the commutant; $hGh^T = G$), the basis
`@K` of $\ker(h-1)\cap L$ (dimension 24, order-5 element, for 60 candidates; dimension 56, involution, for 4),
`@v` and `@w` $= vK$. `witnesses-sieve.tsv`: the 13 vectors found by lattice sieving and their 13 images under the isometries. `isometry/cand-aa-bb.txt.gz`:
$U$ with $U G_b U^T = G_a$, $U = L_a N d L_b^{-1}$ ($N$ realizes the outer automorphism, $d$ in the commutant).

**`other/`** — `R28x4-orbit{0,1}`, `P56x2-cand{0,1}`: Gram matrices of rank 112;
`WbR28x2-Ur-t{12,17}`: the rank-56 lattices $U_r$ of Proposition 3.14; `witnesses.tsv`.
