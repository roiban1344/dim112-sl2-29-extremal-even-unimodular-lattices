"""The finite check excluding the "diagonal case" in the proof that SL_2(29) is normal in Aut(L_112).

Situation (fact F4 of the section of the paper on the automorphism groups): if S = SL_2(29) sat
diagonally in two components of E(A), then
V = V_1 + V_2 (S-invariant, 56-dimensional each) and s -> (s on V_1, identity on V_2) would be a
homomorphism from S into A = Aut(L_112). In particular the image c = (-1, +1) of s = -1 is an involution
of the centralizer C_A(S), and g -> P_- g + P_+ (P_+- = (1 +- c)/2) preserves L_112.
Check: for each involution c != +-1 of C_A(S) (48 elements, recomputed here), P_- g + P_+ is not an
integral matrix in the L_112-basis for some generator g of S. Since s -> P_- s + P_+ is a homomorphism, it maps S
into A iff it does so on the two generators g1, g2; so the diagonal case cannot occur.

Requires SageMath. Run time: about 1 minute.
Run:  python3 code/automorphisms/aut_diagonal.py
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
for d in ("..", "../sage_tools", "../genus", "../automorphisms"):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), d))
from aut_common import Setup  # noqa: E402
from lib import certs  # noqa: E402
from lib.report import Report  # noqa: E402


def main():
    from sage.all import QQ, ZZ, identity_matrix
    ap = argparse.ArgumentParser(description="the diagonal case (fact F4 of the section on the automorphism groups)")
    ap.add_argument("--data", default=None)
    certs.add_arguments(ap)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    rep = Report("aut_diagonal", a.out)
    st = Setup(a.data, a.certificates)
    cent = st.centralizer()
    rep.check("C_A(S) has 48 elements, all commuting with the generators of S",
              len(cent) == 48 and all(X * h == h * X for X in cent for h in st.s112))
    I2 = identity_matrix(ZZ, 112)
    invs = [X for X in cent if X * X == I2 and X != I2 and X != -I2]
    rep.value("involutions other than +-1 in C_A(S), with their traces", sorted(int(X.trace()) for X in invs))
    survivors = 0
    for c in invs:
        Pm = (I2 - c).change_ring(QQ) / 2
        Pp = (I2 + c).change_ring(QQ) / 2
        survivors += all(all(x in ZZ for x in (Pm * h + Pp).list()) for h in st.s112)
    rep.value("involutions c for which g -> P_- g + P_+ preserves L_112 for both generators", survivors)
    rep.check("none: the diagonal case is excluded", survivors == 0)
    rep.finish()


if __name__ == "__main__":
    main()
