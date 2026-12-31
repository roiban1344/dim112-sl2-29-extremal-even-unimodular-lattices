# The extremal lattices of dimension 56 with an action of SL₂(29)

These programs do the computations of the corollary on dimension 56 (row W56 of the table of computations). They use the
data of this repository and generator matrices printed in the literature.

| program | what it shows |
|---|---|
| `wb_lattices.py` | From `../../construction/W_b2/base-*.txt`: the 30 lattices $L_d$, $d\in\mathbb P^1(\mathbb F_{29})$, between $B_0$ and $B_0^\#$ are even unimodular, and the 12 units of $O$ have orbits of lengths 6, 6, 6, 6, 3, 3 on them. It writes the representatives $(1{:}0),(0{:}1),(1{:}1),(5{:}1)$ (length 6) and $(2{:}1),(9{:}1)$ (length 3) to `data/W{s}_{t}.json`. |
| `wb_minimum.py` | With the interval enumerator of `wb2-minimum/enumeration/`: the four lattices from orbits of length 6 have no non-zero vector of norm at most 4, so they are extremal; the two from orbits of length 3 have exactly 16,240 vectors of norm 4. |
| `iso.py` | Integral isometries $L_{(1:0)}\cong L_{(5:1)}$ and $L_{(0:1)}\cong L_{(1:1)}$ (`results/iso_*.json`). |
| `nu.py` | The full set of values of the invariant $N(u)$ for a lattice with a large known group. |
| `literature.py` | The extremal lattices of the literature from their published constructions, written to `data/`: Ozeki's (`Ozeki`), the seven of Harada and Miezaki (`HM_*`), `dim56min6`, $L_{56,2}(\mathfrak M)$ (`M`) and $L_{56,2}(\tilde{\mathfrak M})$ (`L_56c`) from the catalogue of Nebe and Sloane (`catalogue/`), $B^{(4)}_{56,1}$ of Batut, Quebbemann and Scharlau (`BQS`), and the lattice $L_{56}$ of `L112.01/construction/` (`Mt`, isometric to $L_{56,2}(\tilde{\mathfrak M})$). |
| `gen.py` | $N(u)$ for 8 vectors $u$ of a lattice with a small known group. |
| `iso_bqs.py` | An integral isometry $B^{(4)}_{56,1}\cong L_{56,2}(\mathfrak M)$ (`results/iso_BQS_M.json`). |
| `compare.py` | Compares the recorded values and checks the three isometries exactly. |

## The invariant

For a vector $u$ of norm 6 of an extremal even unimodular lattice $L$ of dimension 56 let
$V(u)=\{v\in L:(v,v)=6,\ (u,v)=3\}$ (3,728 vectors). For each row of the Gram matrix of $V(u)$ take the histogram of its
entries −6, …, 6, and sort these histograms; $N(u)$ is recorded as the first 16 hexadecimal digits of the SHA-256 of the
sorted table. Isometric pairs $(L,u)$ have the same record, so the set of values over all $u$ is an isometry invariant of $L$.

`nu.py` and `gen.py` first collect all 15,590,400 vectors of norm 6 (the coefficient of the extremal theta series) and
fail unless they hold exactly this number of distinct vectors, each of norm 6. `nu.py` then computes $N(u)$ for one $u$ in
every orbit of the known group. Floating point (float32) only holds integers far below $2^{24}$.

## Results

| lattice | program | orbits or sample | distinct values |
|---|---|---|---|
| $L_{(1:0)}$, $L_{(5:1)}$ | `nu.py` | 642 orbits each | 642, the same set for both |
| $L_{(0:1)}$, $L_{(1:1)}$ | `nu.py` | 642 orbits each | 642, the same set for both |
| $L_{56,2}(\mathfrak M)$ | `nu.py` | 38 orbits | 38 |
| $L_{56,2}(\tilde{\mathfrak M})$ | `nu.py` | 656 orbits (`Mt`), 3,280 orbits of a subgroup (`L_56c`) | 75, the same set for both |
| `HM_C8`, `HM_C10`, `HM_C12`, `HM_C14`, `HM_C34`, `HM_C46`, `HM_L56`, `Ozeki`, `dim56min6` | `gen.py` | 8 vectors each | none in the four sets above |

The sets of $L_{(1:0)}$, $L_{(0:1)}$, $L_{56,2}(\mathfrak M)$ and $L_{56,2}(\tilde{\mathfrak M})$ are pairwise disjoint. So
these four lattices are pairwise non-isometric, and none of the nine lattices in the last row is isometric to any of them.

## Running the programs

They need Python 3.11 or later with cypari2, fpylll and numpy, and gcc. Each ends with a line that starts with `PASS` and
exit status 0; any other end is a failure. `python3 compare.py` checks the recorded results in a second. `bash run.sh`
repeats everything.

| command | time (4 cores) |
|---|---|
| `python3 wb_lattices.py` | 30 s |
| `python3 literature.py` | 2 s |
| `python3 wb_minimum.py -j 4 -J 4` | 25 min |
| `python3 nu.py NAME` for `W1_0 W5_1 W0_1 W1_1 M Mt L_56c` | 5–8 min each, `L_56c` 30 min |
| `python3 gen.py NAME` for the nine lattices of the last row | 5–7 min each, `Ozeki` and `dim56min6` 35 min |
| `python3 iso.py W1_0 W5_1`, `python3 iso.py W0_1 W1_1` | 40 min each |
| `python3 gen.py BQS --save`, then `python3 iso_bqs.py` | 5 min each |

`nu.py`, `gen.py`, `iso.py` and `iso_bqs.py` need 6–9 GB of memory; on a machine with 16 GB run them one at a time.
`results/` holds the recorded values, the isometries, and the logs. The two logs of `iso.py` and that of `nu.py L_56c` were
written before the final `PASS` line was added to the programs; `compare.py` checks these results.
