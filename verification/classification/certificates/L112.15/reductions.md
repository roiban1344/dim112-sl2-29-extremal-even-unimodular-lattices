# Reductions used in Theorem 6.7

All norms are squared lengths and all matrices act on row vectors. The Gram matrix and the marked generators are those of L112.15. The marked matrices and the exact verification commands are in the [verification guide](REPLAY.md).

## Moving to the marked sublattice

The reduction modulo 29 of (29H^{-1}), where (H) also denotes a row-basis matrix, has rank one. The orbit of its defining projective functional consists of all thirty lines of a two-dimensional space over (mathbb F_{29}). A vector gives an evaluation map from that two-dimensional space to (mathbb F_{29}). This map has a nonzero kernel, so the vector belongs to at least one of the thirty group images of the sublattice. Applying the inverse isometry moves it into (H). The bridge record verifies the rank and orbit size and the fixed-point-free relation (C^{29}=I) for the marked element (C). [Fixed Gram bridge](records/FIXED-Q8-ORDER29-TRIANGLE-BRIDGE-INDEPENDENT.txt)

## The reductions at norms 4 and 6

Write (m) for the projected squared length multiplied by three, using the fixed sublattice of an order-three element. Over the marked orbit of 203 projections the sum of the three-times-projection operators is (174I-SD), with (S^2=5I), (D^2=29I) and (S,D) commuting and self-adjoint. The mean of (m) is therefore at most (q(174+sqrt{145})/203<q) for a vector of norm (q). The rescaled rank-32 projection lattice is even and has no norm-2 vector. Thus at norm 4 some projection has (m=0), and at norm 6 some projection has (m=0) or (4). The zero-projection checks cover the intersection and compatible cosets. At (m=4), the signed norm-five tests and the sum-zero identity for the signed norm differences force the two signed norms to be (6,6). The corresponding fourteen parity equations constrain the complementary cosets. The terminal record ties the remaining source ranges to the completed searches. [Norm 4](records/ZERO-C3-ABSOLUTE-FOUR.txt) · [Norm 6](records/U15-NORM-SIX-FINAL-RECHECK.txt)

## Signed components at norm 8

Let (J) be the rational isometric involution with (JCJ=C^{-1}). For (s=pm1), put (u_j^s=xC^j(I+sJ)) and use the normalized squared length (B(u_j^s,u_j^s)/2) on this eigenspace. It equals (8+s a_j), where (a_j=B(xC^j,xC^jJ)=B(x,xC^{2j}J)). Since (C) is fixed-point-free of order 29, (sum_j C^{2j}=0), and hence (sum_j a_j=0). The small-component exclusions yield (|a_j|leq3).

The reflection identity is
[
 u_j^s+u_{-j}^s=u_0^s(C^j+C^{-j}).
]
The normalized signed form is integral, so the norm modulo two is additive. The fourteen opposite-pair discrepancies at a center are consequently determined by its signed component alone. If the profile is reflection-symmetric, translate its center to zero. Its even weight forces (a_0) even. The verified discrepancy equations place both components in the signed parity sublattices of index (2^{14}). At (a_0=0), the complete norm-eight shells of sizes 2,258,256 and 2,252,208 have no compatible gluing. At (a_0=pm2), the smaller norm is six and every one of the 38 or 29 source orbits has an empty complementary fiber through norm ten. [Reflection records](records/U15-Q8-ORDER29-REFLECTION-FINAL-RECHECK.txt)

For nonreflection profiles, the covered triangle supplies a pair of odd centers with the same smaller sign. Its oriented difference is reduced to (d=1) or (2). To determine the kernel of the paired projection, suppose (x(I+sJ)=xC^d(I+sJ)=0), then (xJ=-sx) and (xC^dJ=-sxC^d). On substituting (C^dJ=JC^{-d}), the second equation gives (xC^{2d}=x). The fixed-point-free relation implies (x=0). On (H) the image has index (29^3) in the pair of signed coordinate lattices and the quotient has exponent 29, as checked by the bridge matrices. Therefore membership is equivalent to the three congruences used in the records. The recovered rational norm form has denominator 29. The two discrepancy masks determine the original even-weight profile because a common kernel profile is invariant under both reflections, hence invariant under a nonzero translation and constant. The constant-one profile has odd weight. [Affine cover](records/FIXED-Q8-ORDER29-TRIANGLE-COVER-VERIFY.txt) · [Paired Gram checks](records/FIXED-Q8-ORDER29-TRIANGLE-BRIDGE-INDEPENDENT.txt)
