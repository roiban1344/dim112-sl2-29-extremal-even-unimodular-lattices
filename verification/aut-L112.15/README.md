# Aut(L112.15) = SL₂(29)

Output of

    sage -python code/normalizer.py L112.15 L112.03 L112.08 L112.13 L112.02

(passagemath 10.x with GAP; about 21 minutes on 4 cores, of which L112.15 takes 2 minutes). For each lattice it prints the centralizer order |C(S)| of the given SL₂(29) = S, found as the isometries in the integral commutant End_S(L), and the number of isometries inducing the outer automorphism α of S. The proof that Aut(L112.15) normalizes S is Proposition `prop:aut15` of the paper (Section "The automorphism group of L112.15").

| lattice | rank of End_S(L) | \|C(S)\| | isometries inducing α | \|N(S)\| | in the paper |
|---|---|---|---|---|---|
| L112.15 | 8 | 2 | 0 | 24,360 | new: Aut = S |
| L112.03 | 16 | 4 | 0 | 48,720 | control, agrees |
| L112.08 | 16 | 2 | 2 | 48,720 | control, agrees |
| L112.13 | 16 | 2 | 0 | 24,360 | control, agrees |
| L112.02 | 32 | 12 | 12 | 292,320 | control, agrees |

The first line of `output.txt` is the check of the characters of SL₂(29) used in the proof.
