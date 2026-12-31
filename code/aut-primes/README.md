# Primes dividing |Aut(L)| for an extremal even unimodular lattice L of dimension 112

Programs for Proposition `prop:aut-primes` (Section "A remark on the primes dividing the order of the automorphism
group"). Not used in the classification. Computer-assisted.

| file | content | output |
|---|---|---|
| `sieve.py` | types p-(z,d)-s of an automorphism of prime order p allowed by s <= min(z,d), z = s mod 2, Nebe's Remark 3.2 (b)(d) (arXiv:1409.8473) and density bounds for F and Z (Cohn-Elkies for n <= 36, Blichfeldt above) | `type-sieve.txt` |
| `span.py`, `lp.py`, `run_all.py` | linear programme on the theta series of the fixed lattice F (modular for Gamma_0(p) with character, Fricke involution to sqrt(p) F^#). `span.py` spans the space by theta series of actual p-elementary lattices and solves the LP exactly (pplpy); `lp.py` uses PARI's `mfatkininit` calibrated on actual lattices (fails calibration in weight >= 26) and exact Farkas certificates | `results.txt` |
| `uniq.py`, `fam.py`, `ext.py` | the feasible region is one point for 11-(10,12)-10 and 13-(8,16)-8; the coefficients computed (m <= 39 for p = 11, m <= 79 for p = 13) are non-negative even integers and satisfy a_F(m) = a_L(m) mod 2p (a_L from the extremal form of weight 56, `ext.py`); nothing is claimed for larger m. Exit status 1 if a check fails | `uniq-11-12-10.txt`, `fam-13-16-8.txt` |
| `c37.py` | 37-(3,4)-3: F = sqrt(37) F'^#, F' even of dimension 4 and determinant 37; a Gram matrix of F' with min F = 10 and the congruences mod 74 for the coefficients m <= 39 (norms up to 78) | `c37.txt` |
| `tlp.gp` | PARI helper | |

Results: for p = 11 the types 11-(6,52)-6, 11-(9,22)-9 and 11-(10,12)-8 are infeasible; 11-(10,12)-10 and 13-(8,16)-8 are
feasible with a unique theta series; for 37 a fixed lattice exists. Control: the type 11-(8,16)-8 in dimension 96 is
infeasible, as in the literature. In `results.txt` a type is excluded when one of the two routes returns an exact
infeasibility; a failed calibration or an insufficient rank means only that this route gives no answer for the type.

```
python3 sieve.py                     # seconds, plain Python
python3 run_all.py                      # a few minutes; needs cypari2, numpy, scipy, pplpy
python3 uniq.py 11 12 10 40
python3 fam.py 13 16 8 80
python3 c37.py
```

Run with PARI 2.19.1 (cypari2 2.2.9), pplpy 0.10.0, Python 3.13. With PARI 2.17.3 `lp.py` stops with an error for the first type.
