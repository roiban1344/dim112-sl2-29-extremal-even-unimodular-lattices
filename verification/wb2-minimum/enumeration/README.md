# The enumerations

`enumerate.c` is a Fincke–Pohst enumeration in interval arithmetic that cannot miss a vector.

* `prepare.py` computes the decomposition `G = Vᵀ diag(D) V` and the centres of the targets exactly in rationals and writes
  every rational as an interval of doubles containing it.
* Above the level where the search tree is split, every binary64 result is widened outward by `|a|·2⁻⁵¹ + 2⁻¹⁰⁶⁰`. Below it the
  program rounds toward −∞; upper ends are computed as negatives of lower ends, and a square root is moved up by one unit
  in the last place. Both give enclosures.
* Every integer in the admissible range, enlarged by one on each side, is visited. A branch is cut only when the lower end
  of its partial norm exceeds the radius, and every leaf is tested exactly in 128-bit integers.
* `ranges.py` bounds every integer that the program forms, so all conversions are exact and no sum overflows.

## The run

`logs/jobs.txt` lists the 613 jobs; `logs/` holds every log and every output of mode C. The jobs ran on x86-64 (AMD Zen 4)
and Arm (AWS Graviton3) machines on 2026-12-30 and took about 85 CPU hours.

| mode | jobs | result |
|---|---|---|
| T | 256 parts | 9,293,340 vectors of $b\le116$ up to sign |
| N | 32 parts | no vector |
| C | 325 chunks of at most 40 targets | no vector for the twelve lattices; the control has its hit of norm 120 |

`check.py` checks that these logs form a complete run and that the output of mode T is `../data/T116.bin`.

122 of the T parts were run with a build that widened every result outward, at all levels, instead of switching to directed
rounding. The two builds may be mixed: the levels above the split, which number the parts, are the same source code in both, in
binary64 operations (+, −, ×, /, sqrt, fabs, floor, ceil) rounded to nearest and without contraction. IEEE 754 fixes the
result of each of these operations, so the list of prefixes and its order do not depend on the build or on the machine.
Consistently, all parts report the same number of prefixes, and the outputs of parts run with both builds are
byte-identical.

## To repeat it

```
gcc -O3 -std=c11 -fno-fast-math -ffp-contract=off -frounding-math -o enumerate enumerate.c -lm
python3 prepare.py T ../data/T116.in 116 T.in
python3 prepare.py N ../data/Mprime.in 232 N.in
python3 prepare.py C ../data/Mprime.in C.in
./enumerate T T.in T-0.bin 8 0 256                     # parts 0..255
./enumerate N N.in 8 0 32                              # parts 0..31
python3 prepare.py targets ../data/Mprime.in ../data/targets/L112.05.txt.gz 40 40 L112.05.001.tgt      # targets 40..79
./enumerate C C.in L112.05.001.tgt C-L112.05.001.out   # about a minute
```

Write the output of each job, followed by a line `exit <status>`, to `<mode>-<part>.log`; with `jobs.txt` in the same
directory, `python3 check.py DIR` checks the new run without using the logs here.
