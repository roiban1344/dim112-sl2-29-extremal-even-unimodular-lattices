# L112.01 — construction and evidence

[entry](entry.toml)

**What it is.** An even unimodular lattice of rank 112 with minimal norm 10, the largest possible for an even
unimodular lattice in this dimension (extremal). It is the lattice $L_{112}$ of the paper
[An extremal even unimodular lattice in dimension 112](https://github.com/roiban1344/112-dimensional-extremal-even-unimodular-lattice),
which contains the full proof, the data and the verification code. This page is a summary.

## Construction

Let $L = L_{56,2}(\tilde M)$ be the 56-dimensional extremal even unimodular lattice of Nebe (minimal norm 6,
automorphism group containing $\mathrm{SL}_2(29)$). Its endomorphisms commuting with $\mathrm{SL}_2(29)$ form a maximal order
$\tilde M$ in a definite quaternion algebra; take $\tau \in \tilde M$ with $\tau^2 = -5$. Then

$$L_{112}^{(1)} = \{\, (x, v)/\sqrt2 \;:\; x, v \in L,\ v \equiv x\tau \pmod{2L} \,\}.$$

The paper (§3) describes all $\mathrm{SL}_2(29)$-equivariant gluings of two copies of $L$ modulo 2; this choice of $\tau$ is the one
with minimum 10.

## Why the minimum is 10

A vector of norm at most 8 would have components $(x, v)$ with $(|x|^2, |v|^2)$ one of $(6,6), (6,10), (10,6), (8,8)$. Using
$\mathrm{SL}_2(29)$ these become finitely many checks on classes modulo $2L$ (656 classes of minimal vectors, 1,517,130 orbits of
norm-8 vectors), each settled by a published certificate or a canonical-form lookup. Several independent routes
were run; the logic from the computed facts to the theorem is formalized in Lean. See §§4–6 of the paper.

## Automorphism group

Order 1,169,280 = 2 · 24,360 · 48 / 2: $\mathrm{SL}_2(29)$, its centralizer of order 48 ($\mathrm{SL}_2(3) \circ C_4$), and an
automorphism inducing the outer automorphism of $\mathrm{SL}_2(29)$. That this is everything uses the classification of
finite simple groups (paper §8, Appendix F). `generators.txt` has 5 generators in the basis of `gram.txt`.

## History

Found 2026-10-13 (as "candidate C"); paper and data released 2026-10-18. Before it, the highest dimension with a
known extremal even unimodular lattice was 88.
