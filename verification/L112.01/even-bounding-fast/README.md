# The check of the even cosets with a fused integer kernel

Step (c) of `code/verify/v7_even_bounding.py` checks
|<w0, u>| <= 6 for the 1,527,984 even-coset certificates w0 and all 7,795,200 minimal vectors u of L56 (one of each
±-pair). `v7_even_bounding.py` computes the products in float32 blocks and writes the 1.5 million × 7.8 million matrix through
memory (about 24 CPU hours). `v7_fast.py` does the same check with `maxinner.c`, which computes (w0 G)·u in int16 ×
int16 → int32 with AVX-512 VNNI and keeps only the running maximum. The bounds |w0 G| <= 42, |u| <= 135 and
56 · 42 · 135 < 2^31 are checked at run time, so the sums are exact. Steps (a) and (b) and the expansion of the
minimal vectors are done by `code/lib/`, as in v7.

```
# from verification/L112.01
OMP_NUM_THREADS=4 python3 even-bounding-fast/v7_fast.py     # needs gcc and a CPU with AVX-512 VNNI
```

`v7_fast.out` is the run of 2026-12-31 (4 cores shared with another job; kernel 2,935 s, about 1.5 CPU hours on
free cores). The counts of (norm, largest inner product) are (12, 5) 41,437, (12, 6) 692, (16, 6) 1,465,524 and
(20, 6) 20,331, as in the table of the paper.
