# L112.02: certificate package (route D)

*Draft, 2026-10-25. Not yet reviewed by a person. The audit (claims A09) covered routes 1 and 2 only; route D
has not been audited.*

This package checks that L112.02 has no nonzero vector of norm ≤ 8, so its minimum is 10. The main route is **route D**:
integer arithmetic and interval-arithmetic enumeration only, with certificates for all four collision types. It reads
only the public Gram matrix and generators and the files of this directory.

| item | value |
|---|---|
| inputs | [gram.txt](gram.txt) and [generators.txt](generators.txt): symbolic links to [../../lattices/L112.02/](../../lattices/L112.02/) (`verify.py` reads them from the directory above `verification/`) |
| checker | `verification/verify.py` (Python 3.11+, numpy), `verification/kernels.c` (built by `verify.py` with `cc -O3 -fopenmp -shared -fPIC`), `verification/enum_interval.c` (built with `cc -O2 -std=c11 -fno-fast-math -ffp-contract=off -lm`) |
| small data (git) | `verification/data/`: `frame.txt`, `min6-reps-{A,B}.txt`, `odd-certificates.txt`, `identify-{A,B}.txt` (0.47 MB) |
| release assets (not in git) | `verification/assets/norm8-orbits-A.npz` (36,543,893 bytes), `verification/assets/certificates-88.npz` (16,856,073 bytes) |
| hashes | [SHA256SUMS](SHA256SUMS) (files in git; the two inputs through the links), [assets.SHA256SUMS](assets.SHA256SUMS) |
| basis | route D works in the coordinates of `gram.txt` = `lattices/L112.02/gram.txt` (the frame `YA`, `YB` is given in those coordinates), so the map to the public basis is the identity |

```
# put the two release assets into verification/assets/, then
cd certificates/L112.02
sha256sum -c SHA256SUMS assets.SHA256SUMS
OMP_NUM_THREADS=3 python3 verification/verify.py      # about 8.8 CPU-hours, 3.4 h on 3 cores, 2.5 GB; last line PASSED
python3 verification/identify.py                      # optional, seconds: A ≅ L_56,2(M~), B ≅ L_56,2(M) (not used in the proof)
```

`--skip-min` and `--sample N` give a partial run, which the script labels as such; it is not a verification.

## What it checks

L112.02 = X = {(x Y_A + v Y_B)/2 : v ≡ xφ (mod 2)}, with A, B even unimodular of rank 56. A vector of norm ≤ 8 would
have type (6,6), (6,10), (10,6) or (8,8) (README of the original package, §2; midpoint lemma = Lemma 5.1 and
Corollaries 5.2, 5.3 of the L112.01 paper).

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

**What has to be trusted.** The interval enumerator `enum_interval.c` (step 2; the same file as in the L112.01
package, sha256 `80d0ffca…`); the C kernels `kernels.c` (canonical form by walking all group elements, maximum of
integer inner products); numpy integer arithmetic; the compiler; the midpoint lemma and the reduction to four types
(short hand proofs, not peer reviewed).

## Second routes (cross-checks, not part of the proof)

Routes 1 (canonical-form table lookup plus coset certificates, as for L112.01) and 2 (fpylll closest-vector enumeration,
floating point) were computed earlier in the research basis `research-gram.txt`; they are not yet described here. They are
cross-checks only. Routes 1 and 2 share the frame f and the orbit tables with each other. Route D was rebuilt from the
Gram matrix and the generators without their data, code or results, but all three share the Gram matrix, the generators,
the reduction to four types and the midpoint lemma, so agreement does not check those.

**Basis of the second routes.** `research-gram.txt` is the basis used in routes 1 and 2 (research file
`runs/2026-10-18-sl29-genus/class1/X1-gram-112.txt`, recorded there as LLL-reduced). The isometry
`lattices/L112.02/isometry-research-basis.txt` is a matrix M with M·G·Mᵀ = G_research (G = `gram.txt`). This
identity was checked on 2026-10-25 (exact integer arithmetic); det M = ±1 then follows because both Gram matrices
have determinant 1.

## Provenance

- Ported on 2026-10-25 from `~/dev/lattice-collection/lattices/L112b/verification/` (that repository has no commits).
  The code is byte-identical (`verify.py` `a645553a…`, `kernels.c` `bc494ba5…`, `enum_interval.c` `80d0ffca…`,
  `identify.py` `fb557269…`). The data and assets match `[collection.sha256]` and `[collection.release_assets]` of the
  lattice-collection `entry.toml`. Not copied: the built `kernels.so`, `enum_interval` and `__pycache__`.
- `generators.txt` here (= `lattices/L112.02/generators.txt`, `4f203c62…`) differs from the lattice-collection file
  (`5fa8c4f3…`) only in the comment line (name L112b → L112.02). The integer matrices are identical (checked on 2026-10-25).
- The data were generated by research `an unpublished script` (last commit `94a0f1c`).
- Earlier full run: 2026-10-20 21:37 → 10-21 01:02, PASSED (unpublished log;
  systemd: 8 h 47 min CPU, 3 h 24 min wall, 2.5 GB). Its inputs were rewritten during the run (mtime 22:08), and it
  recorded no input hashes or versions.
- Re-run from this package with frozen inputs: 2026-10-25 10:38 → 13:22 JST, PASSED, exit 0, 7 h 14 min CPU,
  inputs unchanged (same machine and conda env as 10-20, so not an independent environment). Record in
  [rerun-2026-10-25/](rerun-2026-10-25/).
