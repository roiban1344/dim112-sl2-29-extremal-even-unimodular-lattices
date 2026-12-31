"""SL_2(29)-equivariant isometries between two 56-dimensional lattices with an action of SL_2(29)
(used by identify_nebe.py). Requires SageMath (GAP, PARI).

Given lattices L' (Gram G', generators z', w') and L (Gram G, generators g1, g2):
  1. an isomorphism <z', w'> -> <g1, g2> is found by GAP on the reductions modulo 3 (faithful on finite
     groups of integer matrices); images are written as words in g1, g2 and recomputed as integer matrices;
     both classes of the outer automorphism of SL_2(29) are tried;
  2. the equivariant maps T (z' T = T phi(z'), w' T = T phi(w')) are computed exactly (an 8-dimensional
     space), and their integral part H is taken (saturation);
  3. on H, Q(T) = tr(G'^{-1} T G T^T) is positive definite and equals 56 on isometries; all T with
     Q <= 56 are enumerated (qfminim, checked complete against the exact enumerator) and T G T^T = G' is
     checked in integers.

Not to be confused with sage_tools/equivariant.equivariant_isometries, which works on lattices of rank 112 inside
V + V with a known commutant, without GAP. Here the two 56-dimensional lattices come with different
generators, so the isomorphism of the groups is found first (step 1).
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
for d in ("..", "../sage_tools", "../genus", "../automorphisms"):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), d))
from lib import require  # noqa: E402


def equivariant_isometries(Gp, zp, wp, G, g1, g2, rep, n=56):
    """List of (T, phi(z'), phi(w')) for the first outer class admitting isometries, or [] if none.
    T: integer matrix with T G T^T = G' and z' T = T phi(z'), w' T = T phi(w') (rows of T = images of the basis
    of L' in the basis of L). Returns all such T up to sign for that class.
    """
    from aut_common import intertwiners
    from exact_qfminim import qfminim_checked
    from sage.all import GF, QQ, ZZ, lcm, libgap, matrix
    from equivariant import word_lifter
    F3 = GF(3)
    GA = libgap.Group([libgap(zp.change_ring(F3)), libgap(wp.change_ring(F3))])
    GB = libgap.Group([libgap(g1.change_ring(F3)), libgap(g2.change_ring(F3))])
    rep.check("both groups have order 24360", int(GA.Size()) == int(GB.Size()) == 24360)
    iso = libgap.IsomorphismGroups(GA, GB)
    rep.check("GAP finds an isomorphism", iso != libgap.fail)
    autA = libgap.AutomorphismGroup(GA)
    tr = libgap.RightTransversal(autA, libgap.InnerAutomorphismsAutomorphismGroup(autA))
    outreps = [tr[k] for k in range(int(libgap.Size(tr)))]
    lift = word_lifter(libgap.EpimorphismFromFreeGroup(GB), [g1, g2])         # words in g1, g2 (equivariant.py)

    Gpi = Gp.inverse()
    for k, alpha in enumerate(outreps):
        phi = libgap.CompositionMapping(iso, alpha)
        zi = lift(libgap.Image(phi, libgap(zp.change_ring(F3))))
        wi = lift(libgap.Image(phi, libgap(wp.change_ring(F3))))
        V = intertwiners([zp, wp], [zi, wi], n)
        rep.value(f"outer class {k}: dimension of the equivariant maps L' -> L", len(V))
        if not V:
            continue
        B = matrix(QQ, [T.list() for T in V])
        B = matrix(ZZ, [r * lcm([x.denominator() for x in r]) for r in B.rows()])
        Hb = [matrix(ZZ, n, n, list(r)) for r in B.saturation().rows()]
        Q = matrix(QQ, len(Hb), len(Hb), lambda i, j: (Gpi * Hb[i] * G * Hb[j].transpose()).trace())
        Q = (Q + Q.transpose()) / 2
        require(Q.is_positive_definite(), "Q.is_positive_definite()")
        dQ = lcm([x.denominator() for x in Q.list()])
        cands = qfminim_checked((dQ * Q).change_ring(ZZ), dQ * n)
        isos = [T for T in (sum(c_ * H_ for c_, H_ in zip(c, Hb)) for c in cands) if T * G * T.transpose() == Gp]
        rep.value(f"outer class {k}: integral equivariant maps with Q <= 56, isometries (up to sign)", [len(cands), len(isos)])
        if isos:
            return [(T, zi, wi) for T in isos]
    return []
