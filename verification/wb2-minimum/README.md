# The minimum of L112.03–L112.14

The twelve lattices of type $W_b^2$ have minimum 10. The paper (section "The minimum of L112.03–L112.14") reduces this to
five facts about the 56-dimensional lattice $B_0$ with its form $b$. This directory holds the enumerations that give the
facts, and the check that the reduction applies to the published Gram matrices.

A vector of norm at most 8 of such a lattice is a pair $(x_1,x_2)$ in $B_0^2$ with $b(x_1)+b(x_2)\le 29\cdot 8=232$ whose
classes in $B_0/M'\cong\mathbb F_{29}^8$ correspond under the gluing map $\Phi$.

| fact | statement | from |
|---|---|---|
| hN | $M'$ has no non-zero vector with $b\le232$ | mode N |
| hT1 | every non-zero class with a vector of $b\le116$ is moved by $S$ to one of 806 representatives | mode T, `check_reduction.py` |
| hT2 | the minimum of $b$ on the class of each representative | mode T, `check_reduction.py` |
| hT3 | the partner class of a representative, on either side, has no vector of $b\le116$ | mode T, `check_reduction.py` |
| hC | 12,426 cosets of $M'$ have no vector within the stated radius (118–134) | mode C |

The deduction from these facts is written out in the paper and checked in Lean in `lean-audit/Audit/Wb2.lean`.

## Checks

```
python3 check_reduction.py         # numpy; 1 minute, 2.5 GB of memory; last line ALL CHECKED
python3 enumeration/check.py       # numpy; seconds; last line PASS
python3 enumeration/ranges.py      # standard library; seconds; last line PASS
```

`check_reduction.py` works in exact integer arithmetic: the enumerated forms are those of $B_0$ and $M'$, the frame of each
lattice reproduces its published Gram matrix, and every case left by the table has a target. `enumeration/check.py`
checks that the logs form a complete run; `enumeration/ranges.py` bounds every integer of the enumerator. None of them repeats
the enumerations. How to repeat them (about 85 CPU hours) is described in [enumeration/README.md](enumeration/README.md).

## Files

| path | contents |
|---|---|
| `data/B0.json` | $b$, the two generators of $S$, the class map $P_0$, its matrices $A_g$, and the reduced basis $U$ used in mode T |
| `data/T116.in`, `data/Mprime.in` | the forms enumerated in mode T, and in modes N and C |
| `data/T116.bin` | the output of mode T: 9,293,340 records `code << 8 \| norm` (little-endian 64-bit), sorted; 74 MB, in the Zenodo record only |
| `data/representatives.tsv` | the 806 representatives with the minimum of their class |
| `data/lattices/` | for each lattice the frame $X_1,X_2$, the action $K_g$, the gluing matrices $\Phi,\Psi$ and the assignment of targets |
| `data/targets/` | the targets of mode C, one per line: key, radius, vector of $B_0$; `control` is a lattice of the same type that has a short vector |
| `enumeration/` | the enumerator, its input program, the logs of the run and their checks |

Programs: MIT. Data and text: CC BY 4.0.
