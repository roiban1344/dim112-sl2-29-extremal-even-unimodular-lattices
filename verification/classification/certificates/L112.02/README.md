# The minimum of L112.02

This package checks that L112.02 has no nonzero vector of norm ≤ 8, so its minimum is 10. It uses integer arithmetic and
enumeration in interval arithmetic only, with certificates for all four collision types, and reads only the Gram matrix, the
generators and the files of this directory. The log in `run/` calls the lattice L112b.

| item | value |
|---|---|
| inputs | [gram.txt](gram.txt) and [generators.txt](generators.txt), the same files as in [../../lattices/L112.02/](../../lattices/L112.02/) (`verify.py` reads them from the directory above `verification/`) |
| checker | `verification/verify.py` (Python 3.11+, numpy), `verification/kernels.c` (built by `verify.py` with `cc -O3 -fopenmp -shared -fPIC`), `verification/enum_interval.c` (built with `cc -O2 -std=c11 -fno-fast-math -ffp-contract=off -lm`) |
| small data | `verification/data/`: `frame.txt`, `min6-reps-{A,B}.txt`, `odd-certificates.txt`, `identify-{A,B}.txt` (0.47 MB) |
| large data | `verification/assets/norm8-orbits-A.npz` (36,543,893 bytes), `verification/assets/certificates-88.npz` (16,856,073 bytes) |
| hashes | [SHA256SUMS](SHA256SUMS) , [assets.SHA256SUMS](assets.SHA256SUMS) |
| basis | the check works in the coordinates of `gram.txt` = `lattices/L112.02/gram.txt` (the frame `YA`, `YB` is given in those coordinates) |

```
sha256sum -c SHA256SUMS assets.SHA256SUMS
OMP_NUM_THREADS=3 python3 verification/verify.py      # about 3 to 4 hours, 2.5 GB of memory; last line PASSED
python3 verification/identify.py                      # optional, seconds: A ≅ L_56,2(M~), B ≅ L_56,2(M) (not used in the proof)
```

`--skip-min` and `--sample N` give a partial run, which the script labels as such; it is not a verification.

## What it checks

L112.02 = X = {(x Y_A + v Y_B)/2 : v ≡ xφ (mod 2)}, with A, B even unimodular of rank 56. A vector of norm ≤ 8 would
have type (6,6), (6,10), (10,6) or (8,8) (the paper, Section 9).

| step | what is checked | kind |
|---|---|---|
| 1 frame and gluing map | `YA G YAᵀ = 2 GA`, `YB G YBᵀ = 2 GB`, `YA G YBᵀ = 0`; A, B even unimodular; every (e_i YA + φ_i YB)/2 is in X, and det comparison gives equality; the two SL₂(29) generators preserve A′, B′; φ commutes with them, preserves (x,x)/2 mod 2, is invertible; the order-3 automorphism cX is compatible with φ | witness (integer identities) |
| 2 min A = min B = 6 | no nonzero vector of norm ≤ 4 in A or B (`enum_interval.c`: outward-rounded intervals, exact 128-bit norms at the leaves) | **exhaustive** (interval enumeration) |
| 3 shell table completeness, norm 6 | the 656 + 656 orbit representatives, moved by all 12180 elements of S/{±1}, give 7,795,200 ±-pairs with distinct classes mod 2 = half the extremal theta coefficient 15,590,400 (computed in the script from weight-28 forms), so all minimal vectors | witness (count = theta coefficient) |
| 4 (6,6) | the classes of A(6)φ and of B(6) are disjoint | witness (set intersection) |
| 5 odd cosets, both directions | for each of the 656 representatives r of A(6), the coset rφ ⊂ B has a certificate w of norm 14 or 18 with \|(w,u)\| ≤ 6 for all minimal u of B; the same from B to A via φ⁻¹ (656 more) | witness (integer inner products) |
| 6 shell table completeness, norm 8 | the 1,517,130 vectors of `norm8-orbits-A.npz` have norm 8 and distinct canonical forms; their orbit sizes (24360 / stabilizer) sum to 36,957,286,800 = the extremal theta coefficient | witness (count) |
| 7 (8,8) | the 505,846 representatives cover all orbits of the table up to cX; each coset xφ ⊂ B has a certificate of norm 12, 16 or 20 with \|(w,u)\| ≤ 6 for all minimal u | witness (integer inner products) |
| controls | 100 deliberately wrong certificates (50 even, 50 odd, in cosets that do contain short vectors) must be rejected | negative controls |

All four collision types are covered: (6,6) by steps 4–5, (6,10) and (10,6) by step 5, (8,8) by step 7. Apart from
step 2, every step checks stored data by integer arithmetic; step 3 and step 6 rely on the extremal theta coefficients
of rank 56 (computed in the script) and on the minimum 6 from step 2.

**What has to be trusted.** The interval enumerator `enum_interval.c` (step 2; the same enumeration code as
in the L112.01 package, which adds only checks of the floating-point environment; its hash is in `SHA256SUMS`); the C kernels `kernels.c` (canonical form by walking all group elements, maximum of
integer inner products); numpy integer arithmetic; the compiler; the midpoint lemma and the reduction to four types
(short hand proofs).

## The run

[run/](run/) has the log of a complete run (about 4 hours on 4 cores, last line `PASSED`). I. Gauvin has verified the minimum
independently, with programs of his own (cited in the paper).
