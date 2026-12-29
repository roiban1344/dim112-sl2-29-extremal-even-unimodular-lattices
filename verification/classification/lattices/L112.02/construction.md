# L112.02 — construction and evidence

[entry](entry.toml)

**What it is.** A second extremal even unimodular lattice of rank 112 (minimal norm 10), not isometric to L112.01.
Its Gram matrix was first published as class $X_1$ of a genus in the supplement of the 112-dimensional paper, where its
minimum was left open. Its extremality has been verified by computation along three routes (below). The third, rebuilt from the Gram matrix and
the generators only, comes with data and a checker (to be published in `certificates/L112.02/`; see [../../STATUS.md](../../STATUS.md) section 2).

## Construction

Nebe's two 56-dimensional extremal lattices $L_{56,2}(M)$ and $L_{56,2}(\tilde M)$ both carry $\mathrm{SL}_2(29)$; they correspond
to the two maximal orders $M$, $\tilde M$ of the quaternion algebra $\mathbb Q_{\sqrt{29},\infty,\infty}$ and are not isometric (the centralizers of
$\mathrm{SL}_2(29)$ have orders 24 and 12). Their quotients modulo 2 are isomorphic as $\mathrm{SL}_2(29)$-modules, and for a suitable
equivariant isomorphism $f$,

$$L_{112}^{(2)} = \{\, (x, v)/\sqrt2 \;:\; x \in L_{56,2}(M),\ v \in L_{56,2}(\tilde M),\ v \equiv x f \pmod 2 \,\}.$$

**Where it comes from.** Every even unimodular lattice of rank 112 on which $\mathrm{SL}_2(29)$ acts like on L112.01 has the form
$L_{56,2}(M) \otimes_M \Lambda$ with $\Lambda$ a unimodular Hermitian lattice of rank 2 over $M$. These $\Lambda$ form one genus of
exactly eight classes (neighbor method, checked against the mass formula). Their minima: three orthogonal sums
(6), one with minimum 8 (two earlier gluings turned out to be the same lattice), two with vectors of norm 8, and two
extremal ones: L112.01 and L112.02.

## Why the minimum is 10

As for L112.01, a vector of norm at most 8 would split as $(6,6)$, $(6,10)$, $(10,6)$ or $(8,8)$. Three routes. Routes 1 and 2 share the orbit tables and the gluing map, so their agreement does not check
those; route 3 was rebuilt without them:

1. **As in the paper.** Orbit tables of both 56-dimensional lattices (656 classes of minimal vectors; 1,517,130 orbits
   of norm-8 vectors, sizes adding up to the right total); certificates for all $2 \times 656$ odd classes (norm 14 or 18,
   inner products at most 6 with every minimal vector) checked in integer arithmetic; canonical-form lookup for
   $(8,8)$ in both directions: no collision. A positive control (another class of the same genus that has norm-8 vectors)
   gives 20 collisions, as it should.
2. **Closest-vector enumeration.** Without canonical forms or the paper's enumerator: for each class, the vectors of
   norm $\le 10$ or $= 8$ in the coset are enumerated directly (fpylll, floating point, no pruning; 509,652 classes for
   $(8,8)$ after using the symmetries that preserve the gluing). None found; controls found every vector they should.

3. **Route D (independent rebuild; data and checker to be published in `certificates/L112.02/`).** Starting from the Gram matrix and the
   $\mathrm{SL}_2(29)$ generators only, without the data, code or results of routes 1 and 2: the frame
   $X \supset \sqrt2 A \perp \sqrt2 B$ from an involution commuting with $\mathrm{SL}_2(29)$; $\min A = \min B = 6$ by
   interval-arithmetic enumeration; complete orbit tables (656 and 1,517,130 orbits); $(6,6)$ by intersecting all
   classes; coset lower-bound certificates for every odd coset and for the 505,846 cosets of type $(8,8)$ (after merging
   orbits by an automorphism of order 3), all re-checked by a second implementation. $A \cong L_{56,2}(\tilde M)$ and
   $B \cong L_{56,2}(M)$ by $\mathrm{SL}_2(29)$-equivariant isometries. The conclusion agrees with routes 1 and 2.

## Automorphism group

Order 292,320 = 2 · 24,360 · 12 / 2: $\mathrm{SL}_2(29)$, its centralizer $C_6 \times C_2$, and an automorphism inducing the outer
automorphism of $\mathrm{SL}_2(29)$; $\mathrm{Aut}/\mathrm{SL}_2(29) \cong D_{12}$, center of order 4. That this is everything follows by the
argument of Appendix F of the L112.01 paper, whose only lattice-specific inputs (centralizer, outer automorphism, and
a check on the involutions of the centralizer) were verified for L112.02. `generators.txt` has generators in the basis
of `gram.txt`. L112.02 also has endomorphisms $\tau$ with $\tau^2 = -5$ commuting with $\mathrm{SL}_2(29)$, like L112.01.

## Files

- `gram.txt`: the published Gram matrix (byte-identical to `certificates/genus_class_1.txt`, tag v2026-10-19.1).
- `research-gram.txt`, `isometry-research-basis.txt`: the basis used in the extremality computations and an isometry to `gram.txt`.

## History

Class $X_1$ appeared in the classification of the genus on 2026-10-18; its extremality was established by the two routes
above on 2026-10-19; route D was completed on 2026-10-20.
