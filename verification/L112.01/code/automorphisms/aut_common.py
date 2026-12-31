"""Shared setup for the computations on Aut(L_112). Requires SageMath.

L_112 sits in V = (L tensor Q) + (L tensor Q) with row vectors (x, v) and inner product
(1/2)(<x, x'> + <v, v'>). Its basis matrix is B = [[I, tau], [0, 2I]] (rows (e_i, e_i tau), (0, 2e_i);
the factor 1/sqrt2 is absorbed in the form), and its Gram matrix is
G_112 = [[3G, tau G], [(tau G)^T, 2G]]. A matrix X on V
(acting on ambient row vectors) preserves L_112 iff B X B^{-1} is integral; in the L_112-basis it is
X_112 = B X B^{-1}, and it is an isometry iff X_112 G_112 X_112^T = G_112.

SL_2(29) acts diagonally, g -> diag(g, g). The endomorphisms of V commuting with it are the block
matrices [[a, b], [c, d]] with a, b, c, d in M' tensor Q (a 32-dimensional space, M' = commutant.npz).
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
for d in ("..", "../sage_tools", "../genus", "../automorphisms"):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), d))
from lib import certs, data, require  # noqa: E402
from equivariant import equivariant_isometries  # noqa: E402

N = 56


class Setup:
    """Matrices of the data in Sage, and L_112 in the basis of G_112."""

    def __init__(self, data_dir=None, cert_dir=None):
        from sage.all import QQ, ZZ, block_matrix, identity_matrix, matrix, zero_matrix
        n = N
        self.G = matrix(ZZ, data.gram(data_dir).tolist())
        self.g1, self.g2 = [matrix(ZZ, g.tolist()) for g in data.generators(data_dir)]
        self.tau = matrix(ZZ, data.tau(data_dir).tolist())
        self.Mb = [matrix(ZZ, X.tolist()) for X in certs.load("commutant.npz", "basis", cert_dir)]
        require(len(self.Mb) == 8 and all(X * g == g * X for X in self.Mb for g in (self.g1, self.g2)), "len(self.Mb) == 8 and all(X * g == g * X for X in self.Mb for g in (self.g1, self.g2))")
        I, Z = identity_matrix(ZZ, n), zero_matrix(ZZ, n, n)
        self.B = block_matrix(ZZ, [[I, self.tau], [Z, 2 * I]], subdivide=False).change_ring(QQ)
        self.Bi = self.B.inverse()
        G112 = self.B * block_matrix(QQ, [[self.G, 0], [0, self.G]], subdivide=False) / 2 * self.B.transpose()
        require(all(x in ZZ for x in G112.list()), "all(x in ZZ for x in G112.list())")
        self.G112 = G112.change_ring(ZZ)
        require(self.G112.det() == 1, "self.G112.det() == 1")
        self.G112i = self.G112.inverse().change_ring(ZZ)
        # The generators of SL_2(29) acting on L_112, in the L_112-basis.
        self.s112 = [self.in_112(block_matrix(QQ, [[g, 0], [0, g]], subdivide=False)) for g in (self.g1, self.g2)]
        self.cert_dir = cert_dir

    def in_112(self, X):
        """Ambient matrix X -> matrix in the L_112-basis (checked integral)."""
        from sage.all import ZZ
        Y = self.B * X * self.Bi
        require(all(x in ZZ for x in Y.list()), "does not preserve L_112")
        return Y.change_ring(ZZ)

    def block_generators(self, Ts):
        """For 8 matrices T on L: the 32 matrices with one block T in position (0,0), (0,1), (1,0) or (1,1),
        in the L_112-basis (rational)."""
        from sage.all import QQ, block_matrix, zero_matrix
        Z = zero_matrix(QQ, N, N)
        out = []
        for t in Ts:
            for pos in range(4):
                blocks = [[Z, Z], [Z, Z]]
                blocks[pos // 2][pos % 2] = t.change_ring(QQ)
                out.append(self.B * block_matrix(QQ, blocks, subdivide=False) * self.Bi)
        return out

    def isometries_from(self, Ts):
        """All isometries of L_112 (up to sign) in the Z-lattice H = { sum y_k X_k integral } spanned by the 32
        block matrices built from Ts. On H, Q(X) = tr(G_112^{-1} X G_112 X^T) is positive definite and equals
        112 on isometries, so they are among the finitely many X with Q(X) <= 112 (PARI qfminim, checked complete against the
        exact enumerator by sage_tools/exact_qfminim.py). The search is sage_tools/equivariant.equivariant_isometries.
        """
        return equivariant_isometries(self.B, self.G112, self.B, self.G112, Ts)

    def centralizer(self):
        """C_A(S): the 48 automorphisms of L_112 commuting with SL_2(29) (both signs).
        """
        half, _, _ = self.isometries_from(self.Mb)
        return half + [-X for X in half]

    def outer_automorphism(self):
        """The automorphism X of L_112 inducing the outer automorphism of SL_2(29), read from
        certificates/outer_automorphism_L112.txt. This method checks only that X is an isometry of L_112;
        that X normalizes S and lies outside S C_A(S) is checked by the scripts that use it.
        """
        from sage.all import ZZ, matrix
        X = matrix(ZZ, certs.load_matrix("outer_automorphism_L112.txt", 112, self.cert_dir).tolist())
        if X * self.G112 * X.transpose() != self.G112:
            raise RuntimeError("outer_automorphism_L112.txt is not an isometry of L_112")
        Xi = X.inverse()
        return X, Xi


def intertwiners(A, B, n):
    """Q-basis of { T in M_n(Q) : A_k T = T B_k for all k } (kernel modulo primes, Chinese remainder
    theorem and rational reconstruction; the result is checked exactly).
    """
    from sage.all import GF, QQ, ZZ, identity_matrix, matrix, previous_prime

    def kernel_mod(p):
        F = GF(p)
        I = identity_matrix(F, n)
        M = None
        for a, b in zip(A, B):
            K = a.change_ring(F).tensor_product(I) - I.tensor_product(b.change_ring(F).transpose())
            M = K if M is None else M.stack(K)
        return M.right_kernel().basis_matrix().echelon_form()
    p, P, acc, piv = ZZ(2 ** 23), ZZ(1), None, None
    for _ in range(60):
        p = previous_prime(p)
        K = kernel_mod(p).change_ring(ZZ)
        if K.nrows() == 0:
            return []
        if acc is None:
            acc, P, piv = K, p, K.pivots()
        else:
            if K.pivots() != piv:
                continue
            u = P * P.inverse_mod(p)
            acc = (acc + (K - acc) * u) % (P * p)
            P = P * p
        try:
            rows = [[QQ(x.rational_reconstruction(P)) if x else QQ(0) for x in r] for r in acc.rows()]
        except (ArithmeticError, ValueError):
            continue
        cand = [matrix(QQ, n, n, r) for r in rows]
        if all(a * T == T * b for T in cand for a, b in zip(A, B)):
            return cand
    raise RuntimeError("rational reconstruction did not converge")


def commutant_in_end_S(st, hs):
    """Basis (coefficients w.r.t. the 32 block generators) of the subspace of End_S(V) commuting with
    all matrices in hs (L_112-basis)."""
    from sage.all import QQ, identity_matrix, matrix
    gens32 = st.block_generators(st.Mb)
    K = identity_matrix(QQ, 32)
    for h in hs:
        hq = h.change_ring(QQ)
        Ys = [sum(c * g for c, g in zip(row, gens32)) for row in K.rows()]
        K = matrix(QQ, [(Y * hq - hq * Y).list() for Y in Ys]).left_kernel().basis_matrix() * K
        if K.nrows() == 0:
            break
    return K, gens32
