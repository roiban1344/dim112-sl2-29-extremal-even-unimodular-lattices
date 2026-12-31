"""The even unimodular lattices of dimension 112 of type W_a^2, that is, the genus of rank-2 unimodular Hermitian lattices
over the maximal order M. It has 8 classes; class 7 is L112.01 (called L_112 below) and class 1 is L112.02.

Setting. L = L_{56,2}(M) is Nebe's lattice for the maximal order M whose centralizer of SL_2(29) has order 24
(built from the definition by nebe/lattices.py, read from out/nebe/M_*), S = <z, w> = SL_2(29) acting on L,
H = Q_{sqrt29,inf,inf} acting on W = L tensor Q from the right (cycloquat.py), with M the right order of L.
For a rank-2 M-lattice Lambda in H^2 with h(l, m) = l_1 m_1* + l_2 m_2*, X = L tensor_M Lambda is the lattice
spanned by (x l_1, x l_2) (x in L, l in Lambda) in W^2 with the form diag(G_M, G_M); X is even unimodular
iff Lambda is unimodular for h. Lambda is stored by a 16 x 16 rational matrix C (rows: a Z-basis in the
coordinates of Lambda_0 = M + M). Isometry of two Lambda's is tested with PARI qfisom, and U(Lambda) computed
with qfauto, on the nine integral forms Tr_{K/Q} trd(m_k h), m_k running over 1 and a Z-basis of M (an
isometry preserving all nine is M-linear and preserves h), K = Q(sqrt29).

Subcommands (SageMath unless stated otherwise):
  local     For p = 2, 3, 5, 7, 29 (the primes dividing |SL_2(29)|): the F_p-algebra spanned by z, w on L/pL has
            dimension 392 = dim End_{M/pM}(L/pL) (the latter computed as the commutant of the right action of M).
            So the image of Z[S] is End_M(L) tensor Z_p at every p (Nakayama), and every S-invariant lattice in W^2 is
            L tensor_M Lambda (Morita).
  mass      zeta_K(-1) = 1/2 and zeta_K(-3) = 157/20 exactly from generalized Bernoulli numbers B_{k,chi_29}, compared
            with Siegel's divisor-sum formulas and with PARI lfun (numerically); the mass
            2^{-4} |zeta_K(-1) zeta_K(-3)| = 157/640 [Gan-Hanke-Yu 2001, Prop. 9.4; = Prop. 9.3 when S_D is empty]. Normalization check in rank 1:
            the unit groups {u : nrd u = 1} of the two classes of maximal orders have orders 24 and 12, and
            1/24 + 1/12 = 2^{-2} |zeta_K(-1)|.
  enum      Kneser neighbours at the prime p = ((7 + sqrt29)/2) of norm 5 (Siegel type: N = Lambda cap Lambda'
            with h(N, N) in p M, Lambda' between N and pi^{-1} N), walked at random from Lambda_0 = M + M with a fixed
            seed (--seed, default 1) until sum 1/|U(Lambda)| reaches the mass 157/640. The classes are labelled 0-7
            by the invariants (|U|, number of vectors of each norm <= 14 of Tr trd h), independently of the order in
            which the walk finds them. Writes out/genus/lambda.txt and genus_classes.txt (see Output below).
  check     (numpy only, integer arithmetic; no SageMath.) For each class j: G_X symmetric, even, det 1 (Bareiss);
            D diag(G, G) D^T = 2 d^2 G_X with G = construction/L56_gram.txt; the generators g1, g2 of construction/ act on X_j:
            s_i = D diag(g_i, g_i) D^{-1} = D diag(g_i, g_i) diag(G, G) D^T G_X^{-1} / (2 d^2) is an integer matrix
            (exact division; G_X^{-1} by exact inversion) with s_i G_X s_i^T = G_X. So X_j is an even unimodular
            lattice in (L~ tensor Q)^2, the space of L_112, invariant under diag(g1, g1), diag(g2, g2). Then: the
            witnesses have norm 8 in their class; the isometry class 7 -> L_112 satisfies
            T G_Y T^T = G_X, det T = +-1, and the one to L_112 commutes with the action of SL_2(29); the reported
            orders sum to the mass: sum_j 1/|U(Lambda_j)| = 157/640 (exact rationals). check verifies this sum, not
            the orders themselves, which come from PARI qfauto in enum .
            = D diag(g_i, g_i) diag(G, G) D^T G_X^{-1}

The distributed files certificates/genus_*.txt hold the classes, a basis and a Gram matrix of each X_j, vectors of norm 8
in the classes 3, 4, 5, and an isometry of class 7 with L_112. enum writes its files to --dest, by default out/genus/, and
compares genus_classes.txt with the distributed file. check reads only the distributed files.

Prerequisite of local, mass and enum: python3 code/genus/lattices.py, which writes out/nebe/.
Run time (one thread): local up to 20 minutes, mass 1 second, enum 16 minutes, check 80 seconds.
Run:  python3 code/genus/genus.py local|mass|enum|check
"""
import argparse
import os
import sys

for d in ("..", "../sage_tools", "../genus", "../automorphisms"):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), d))

from genus_check import check  # noqa: E402
from lib import certs  # noqa: E402



def main():
    ap = argparse.ArgumentParser(description="the genus of rank-2 unimodular Hermitian lattices over M (classes of X = L tensor Lambda)")
    ap.add_argument("mode", choices=["local", "mass", "enum", "check"])
    ap.add_argument("--seed", type=int, default=1, help="seed of the neighbour walk (enum)")
    ap.add_argument("--max-steps", type=int, default=400, help="maximal number of neighbours (enum)")
    ap.add_argument("--data", default=None)
    certs.add_arguments(ap, help="the distributed certificates (read by check and compared with)")
    ap.add_argument("--dest", default=None,
                    help="enum: directory for the files it writes (default out/genus/)")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    if a.mode == "check":
        check(a)
    else:
        import genus_steps
        getattr(genus_steps, "cmd_" + a.mode)(a)


if __name__ == "__main__":
    main()
