# Audit index for the twelve Wb² lattices

This index connects the lower bound F01 to the computation in the W_b^2 package, snapshot
`fa1b68871836f58a992db849d84a6184e8be5b52`, including its release assets. It applies
to L112.03–L112.14. Both tables give paths relative to `certificates/Wb2/`
in that snapshot. [Input and record hashes](WB2-PACKAGE-SHA256SUMS)

The statements of the twelve Lean theorems take five enumeration hypotheses.
The following table traces each to an exhaustive run and to the checks that
identify the mathematical input of that run. The scale on each rank-56
component is $b$, so a lattice norm at most eight gives total component
norm at most $232=29\cdot8$.

| Lean hypothesis | Evidence and its mathematical scope |
| --- | --- |
| `hN` | `recorded/N232/N232.log` and `rerun/N232/N232.log` both give `R=232 hit=-1` and 369,294,599,836 nodes. L2 and L3 identify the Gram matrix of the class-map kernel and its normalized GSO data. The numerical bound is `N232_path`. |
| `hT1` | The four [T116 parts](T116-parts.tsv) give 9,293,340 records through radius 116. K1 reconstructs 18,513,600 distinct signed classes, and K2 checks the action and the coverage by 806 representatives. L1 identifies the Gram and class map. The numerical bound is `T116_path`. |
| `hT2` | The same T116 records and K1–K2 supply lower bounds at the 806 representatives by taking the minimum recorded norm in each class. Vectors of component norm above 116 already satisfy these bounds. |
| `hT3` | K3 checks the partner maps against the complete T116 table and against the target assignments for all twelve lattices. The counts of states 0, 1 and 2 are 0, 6,912 and 12,432. In state 1, absence from the complete T116 table gives norm greater than 116. State 2 refers to the separate C search. Several assignments use the same target. |
| `hC` | The twelve [C target files](C-targets.tsv) contain 12,426 targets with radii 118–134. L5 and L7 check their identities and correspondence to the Lean data. Every result has `hit=-1`, and key, radius, hit and node count agree line by line between the original and enum-v2 runs. The bounds are the `L112*_cvp_path` theorems. |

The four T runs each finished with 654,262 prefixes in the common prefix
sequence. The original C progress files can say `running` after the last
target. Their final output covers every input target, and all twelve enum-v2
progress files explicitly say `finished`. Timing fields were excluded from
the original/rerun comparison.

## Independent checks on the archived files

From the root of the W_b^2 package, verify the files against the overlay's manifest
by passing its path to `sha256sum -c`. From `certificates/Wb2/` in the W_b^2 package, run
the recorded-input checks with Python 3.11 or later.

```sh
python3 -I enum-v2/check-runs.py --runs rerun/T116 --bin assets/runs/T116 \
  --T-input inputs/T116.in --T-gso inputs/gso-T116.txt \
  --N-log rerun/logs/n232.log rerun/N232/N232.log --N-input inputs/Mprime.in
python3 -I enum-v2/check-runs.py --runs rerun/C --tg-dir assets/runs/cvp \
  --C-input inputs/Mprime.in --C-gso inputs/gso-cvp.txt --control cvp-c-control
```

Both checks finish with `ALL PASS`. From the PR root, the PR's verification
environment can also run `python3 code/verify/v5_wb2_links.py --part inputs --part tables --part bounds`.
This checks the L- and K-identities used above. L4 executes the archived
binary in its GSO-output mode. The index records the verification of these
inputs, bounds and results from the completed searches.

The PR snapshot includes `certificates/Wb2/theorem_code_map.md` with the
complete hypothesis-to-code mapping, and `paper/sections/appendix-enumeration.typ`
with the proof of exhaustive traversal (Theorem A.6), the integer bounds
and assumptions A1–A4. The traversal depends on the binary's arithmetic
and evaluation order, the library's decimal conversions and integer I/O,
and the runtime's file operations. Lean checks the deduction from the
five hypotheses and the numerical bounds. The `native_decide` checks use
Lean's native evaluator. The rebuilt theorem types and axiom transcript
agree byte for byte with `lean/axioms.txt`. The elapsed times and the
zero-hit outputs by themselves do not establish exhaustive traversal.
Independent human peer review remains pending.
