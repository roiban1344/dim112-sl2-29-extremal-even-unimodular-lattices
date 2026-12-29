# Extremal even unimodular lattices of dimension 112 with an action of $\mathrm{SL}_2(29)$

> **Note.** This directory is one of the program packages in `verification/` of this repository, kept as it was used for the
> computations except for the redactions listed in [`../REDACTIONS.tsv`](../REDACTIONS.tsv). Its text predates the paper, which is
> in preparation and will supersede it; links to draft chapters (`proof/`, `paper/`) point to files that are not distributed.
> Status statements below are those of the package at the time of the runs. Where they say that the minimum of L112.15 is
> open, see the later report [`../../reports/2026-12-28-L112.15/`](../../reports/2026-12-28-L112.15/).

[日本語](README.ja.md)

There are exactly **fifteen isometry classes** of extremal even unimodular lattices of dimension 112 whose automorphism groups contain $\mathrm{SL}_2(29)$. Their representatives are L112.01–L112.15. The minimum of L112.15 is 10 by the computer-assisted proof in [Theorem 6.7](proof/ch6-minimum.typ). The [verification guide](certificates/L112.15/REPLAY.md) gives the exact witness, the matrix checks and the recorded exclusions.

**This is a preliminary release of a draft that has not been peer reviewed.** Of the eight chapters of the proof,
chapters 1–7 and an appendix on the enumeration are included (chapters 3–5 and the appendix added on 2026-10-25, not yet
reviewed); chapter 8 will follow. The certificate data for L112.02–L112.14 were added to [certificates/](certificates/) on
2026-10-25 and have not been reviewed. [STATUS.md](STATUS.md) records for every step what is proved, what is computer-assisted, what is only computed,
and what is open.

The classification assumes the symmetry group $\mathrm{SL}_2(29)$; it is not a classification of all extremal even
unimodular lattices of dimension 112.

## The result

Lattices are positive definite, and the norm of a vector $x$ is $(x, x)$. The minimum of an even unimodular lattice of
dimension $n$ is at most $2\lfloor n/24 \rfloor + 2$ (Siegel 1969; Mallows–Odlyzko–Sloane 1975; see Conway–Sloane, *SPLAG*, Ch. 7, Cor. 21); a lattice attaining this
bound is called *extremal*. For $n = 112$ the bound is 10. Throughout, $S \cong \mathrm{SL}_2(29)$.

> **Theorem A.** The fourteen lattices $L_{112}^{(1)}, \dots, L_{112}^{(14)}$ listed below are extremal even unimodular
> lattices of dimension 112, pairwise non-isometric, and the automorphism group of each contains a subgroup
> $S \cong \mathrm{SL}_2(29)$. In each case $S$ is normal in $\mathrm{Aut}(L)$, and $\lvert \mathrm{Aut}(L) \rvert$ is
> 1,169,280 (one lattice), 292,320 (one lattice), 48,720 (ten lattices) or 24,360 (two lattices).
>
> **Theorem B.** Let $L$ be an extremal even unimodular lattice of dimension 112 whose automorphism group contains a
> subgroup isomorphic to $\mathrm{SL}_2(29)$ or to $\mathrm{PSL}_2(29)$. Then $L$ is isometric to one of
> $L_{112}^{(1)}, \dots, L_{112}^{(14)}$, or to the lattice $L_{112}^{(15)}$ of Chapter 6, whose minimum is 10 by Theorem 6.7.
>
> **Corollary.** Up to isometry, the number of extremal even unimodular lattices of dimension 112 whose automorphism
> group contains a subgroup isomorphic to $\mathrm{SL}_2(29)$ or to $\mathrm{PSL}_2(29)$ is exactly 15.

Here "isometric" is meant for the lattices alone, forgetting the action: the Corollary counts isometry classes of
lattices, not lattices with a given action of $S$ (those are finer; see [classification/](classification/)). Every
statement uses only the existence of a subgroup isomorphic to $\mathrm{SL}_2(29)$ or $\mathrm{PSL}_2(29)$; a lattice
with the trivial action is not meant. The case of $\mathrm{PSL}_2(29)$ is a separate statement: no extremal lattice of
dimension 112 has $\mathrm{PSL}_2(29)$ in its automorphism group (Chapter 2, Theorem 2.12), so it adds no lattice.

**Status of the theorems.** [STATUS.md](STATUS.md) states, step by step, what each claim depends on. In outline:

- The extremality of $L_{112}^{(1)}$ is the computer-assisted proof published in the repository
  [roiban1344/112-dimensional-extremal-even-unimodular-lattice](https://github.com/roiban1344/112-dimensional-extremal-even-unimodular-lattice)
  (not yet reviewed).
- For L112.03–L112.14 we use the recorded complete enumerations of the five facts in the Chapter 5 reduction. The reduction and numerical bounds were checked independently, and the Lean theorem types and axioms were reproduced. The five enumeration facts are hypotheses of the Lean theorems.
- For L112.02 the independent audit reproduced the two rank-56 short-shell checks and the orbit coverage and gluing checks for the published Gram matrix.
- The automorphism groups and the non-isometry depend on the classification of finite simple groups, through the tables
  of Hiss–Malle (2001, 2002); one step for $L_{112}^{(1)}$ and $L_{112}^{(2)}$ also uses the Schreier conjecture (a
  consequence of the classification); the argument for $L_{112}^{(3)}, \dots, L_{112}^{(14)}$ does not. For $L_{112}^{(3)}, \dots, L_{112}^{(14)}$ the case of the group $2.\mathrm{Ru}$
  is excluded using the Conway–Wales (Rudvalis) lattice, a rank-28 $\mathbb{Z}[i]$-lattice whose $\mathbb{Z}[i]$-linear
  isometry group has center $\mu_4$ and quotient $\mathrm{Ru}$ (Conway–Wales 1973; Höhn 2026, Thm. 1.2); the exclusion
  argument itself is ours (Chapter 5, Part III; not yet reviewed).
- The completeness in Theorem B rests on Eichler's mass formula (Voight 2021; class number one of the icosian order, in
  the irreducible case), on the mass formula of Gan–Hanke–Yu (2001; the genus, of class number 8, in the case $W_a^2$),
  on exact computations (orbit counts, neighbor lattices), and on explicit nonzero vectors of norm at most 8, checked in
  integers, in every other candidate lattice. Chapters 3–5 (new in this release, not yet reviewed) apply the
  Gan–Hanke–Yu formula to this genus and reduce every invariant lattice of type $W_b^2$ to the 231 classes. The vectors, and the 14 isometries that pair 28 of the irreducible candidates, are in [classification/](classification/).
  The proof of $\mathrm{Aut}(L) = N(S)$ for the $W_b^2$ lattices, with the exclusion of $2.\mathrm{Ru}$, is Part III of
  Chapter 5 (Theorem 5.14, Corollary 5.17; new, not yet reviewed).

The bound of fifteen uses the candidate-completeness arguments in Chapters 1–6. The fifteen representatives attain the bound by Theorem A, Theorem 6.7 and the non-isometry results of Chapter 7. The revised status page records the independent checks and their scope. Human peer review remains pending.

**The fifteenth lattice.** $L_{112}^{(15)}$ is the only case in which $\mathrm{SL}_2(29)$ acts irreducibly on
$\mathbb{Q}^{112}$. This module $U_{112}$ has character $2(\chi + \chi^\sigma)$, where $\chi$, $\chi^\sigma$ are the
two Galois-conjugate faithful irreducible characters of degree 28 with character field $\mathbb{Q}(\sqrt 5)$ (Schur
index 2). Its endomorphism algebra is the totally definite quaternion algebra over $\mathbb{Q}(\sqrt 5)$ unramified at
all finite places (the algebra of the icosians), and $L_{112}^{(15)}$ is a module over $\mathbb{Z}[(1+\sqrt 5)/2]$.
Up to $S$-isomorphism there are 92 even unimodular $S$-invariant lattices in $U_{112}$. Of these, 64 contain a vector
of norm 8 in the fixed lattice of an element of $S$; the other 28 form 14 pairs of isometric lattices (the isometry
realizes the outer automorphism of $S$), and in 13 of the pairs lattice sieving with G6K (the General Sieve Kernel) found
a vector of norm 8. All these vectors are checked in integers. The remaining pair gives, up to isometry, the lattice
$L_{112}^{(15)}$. The computer-assisted proof excludes norms 2, 4, 6 and 8 in this lattice and verifies a vector of norm 10. Chapter 7 proves that it is non-isometric to the other fourteen.

## The lattices

| name | $\mathbb{Q}S$-module | $\lvert \mathrm{Aut} \rvert$ | $\lvert C_{\mathrm{Aut}}(S) \rvert$ | family | extremality (see [STATUS.md](STATUS.md)) |
|---|---|---|---|---|---|
| L112.01 ($= L_{112}$ of [roiban1344/112-dimensional-extremal-even-unimodular-lattice](https://github.com/roiban1344/112-dimensional-extremal-even-unimodular-lattice)) | $W_a^2$ | 1,169,280 | 48 | I | computer-assisted proof, published certificates |
| L112.02 | $W_a^2$ | 292,320 | 12 | I | computer-assisted proof; independent shell and gluing checks |
| L112.03 – L112.06 | $W_b^2$ | 48,720 | 4 | II | computer-assisted proof using the recorded enumerations |
| L112.07 – L112.12 | $W_b^2$ | 48,720 | 2 | III | same |
| L112.13, L112.14 | $W_b^2$ | 24,360 | 2 | IV | same |
| L112.15 | $U_{112}$ (irreducible) | $\geq 24{,}360$ | 2 (computed) | — | computer-assisted proof (Theorem 6.7) |

$W_a$ and $W_b$ are two of the faithful irreducible $\mathbb{Q}S$-modules of dimension 56. Their endomorphism algebras are the
quaternion algebra over $\mathbb{Q}(\sqrt{29})$ ramified exactly at the two infinite places, and the quaternion algebra
over $\mathbb{Q}$ ramified at 3 and $\infty$. The
fourteen lattices are built from G. Nebe's 56-dimensional $\mathrm{SL}_2(29)$-lattices $L_{56,2}(\mathfrak{M})$,
$L_{56,2}(\tilde{\mathfrak{M}})$ and $L_{56,6} = L_{56,2}^{(2)}(\tilde{\mathfrak{M}})$ (Nebe 1998, Tables I–II; Catalogue
entries [L_56b](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/L_56b.html) and
[L_56c](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/L_56c.html)), tensored with small quaternionic Hermitian
lattices and glued along the 29-part of the discriminant group.

The column "family" sorts the lattices into four families:

- **I**: the two lattices of type $W_a^2$.
- **II**: $C_{\mathrm{Aut}}(S) \cong C_2 \times C_2$; the outer automorphism of $S$ is not realized.
- **III**: $C_{\mathrm{Aut}}(S) = \{\pm 1\}$, and the outer automorphism of $S$ is realized by an isometry of the lattice.
- **IV**: $\mathrm{Aut}(L) = S$.

Names are `L112.k` in file names and plain text, and $L_{112}^{(k)}$ in formulas. The ordering rule and the provisional
names used before this release are in [lattices/NAMES.md](lattices/NAMES.md).

## Checking the data

```
bash check/quick.sh               # all of the following at once (about 5 minutes); a check that cannot run is reported, never counted as passed
python3 check/check.py            # under a minute, Python 3.11+, standard library only: Gram matrices even and of det 1; generators are isometries; hashes
python3 check/construction.py     # rebuilds L112.03–14 from two copies of Nebe's L_56,6 (under a minute)
python3 check/group_order.py      # order of the group generated by the given generators, compared with entry.toml (GAP, about 2 minutes)
python3 check/faithful.py         # the labelled subgroup is SL_2(29) and contains -1 (GAP, about 2 minutes)
python3 classification/check.py   # every candidate of every module type: witness of norm <= 8, isometry, or one of L112.01-15 (about a minute)
python3 check/claims.py           # the claims ledger docs/claims.tsv: no cycle; N >= 14 and N <= 15 do not depend on the minimum of L112.15
```

These checks establish that the distributed data define even unimodular lattices, that the given generators are
isometries, and that the groups they generate have the stated orders; this gives lower bounds for the automorphism groups.
They do **not** establish the minimum. The minimum is established by the certificates ([certificates/](certificates/):
the published package of L112.01, and the packages of L112.02 and L112.03–L112.14 added on 2026-10-25, not yet
reviewed) and by the proofs; see [STATUS.md](STATUS.md).

## Repository layout

- [STATUS.md](STATUS.md): for every step of the argument, what is proved, what is computer-assisted, what is only
  computed, and what is open; the dependencies on the literature; known gaps.
- [lattices/](lattices/): one directory per lattice with the Gram matrix, generators of the automorphism group (of $S$
  for L112.15), and an entry in the fields of the Nebe–Sloane Catalogue; [lattices/NAMES.md](lattices/NAMES.md) explains the names.
- [proof/](proof/): the written argument (Typst sources). Currently chapters 1–2 (the $\mathbb{Q}S$-modules and the ones
  that split), 3 (the Morita reduction), 4 (the genus of type $W_a^2$), 5 (type $W_b^2$), 6 (the irreducible case), 7
  (automorphism groups and non-isometry) and an appendix on the enumeration; chapter 8 follows.
- [classification/](classification/): all candidate lattices of every module type, with their dispositions, the integer
  witnesses of norm at most 8 and the isometries between paired candidates.
- [construction/](construction/): how the twelve lattices of type $W_b^2$ are built from two copies of a 56-dimensional lattice.
- [certificates/](certificates/): the data for the computer-assisted parts; the pointer to the published package
  of L112.01, the packages of L112.02 and of the $W_b^2$ lattices (draft, 2026-10-25; large files are release assets
  listed by hash), `manifest.json`, and a draft map from the $W_b^2$ reduction lemma to its data.
- [check/](check/): the scripts of the previous section.
- [docs/](docs/): the format of the lattice entries.
- [history/](history/): how the lattices were found, including dead ends.
- [DISCLOSURE.md](DISCLOSURE.md): which tools (including AI) did what, and what a human has checked.
- [CITATION.cff](CITATION.cff), [LICENSE](LICENSE).

## Related work

Extremal even unimodular lattices are known in every dimension $8k \leq 80$ (dimension 72: Nebe 2012; dimension 80:
Bachoc–Nebe 1998, Stehlé–Watkins 2010, Watkins 2012) and in dimension 88 (Sakamoto 2026, two lattices; Gauvin 2026, four
lattices). In dimensions 96 and 104 no extremal even unimodular lattice is known. The first lattice in dimension 112, $L_{112} =$ L112.01, with its paper,
certificates and Lean formalization, is in
[roiban1344/112-dimensional-extremal-even-unimodular-lattice](https://github.com/roiban1344/112-dimensional-extremal-even-unimodular-lattice).

## Authorship, AI, license, citation

roiban1344 directed the work and is responsible for publication. The search, the arguments, the code and the text were
produced with Claude (Anthropic); the main computations were cross-checked by several programs (how
independent they are is stated in [STATUS.md](STATUS.md)); details in
[DISCLOSURE.md](DISCLOSURE.md). Code: MIT; text and data: CC BY 4.0 ([LICENSE](LICENSE)). Cite with
[CITATION.cff](CITATION.cff); take data, proofs and code from the same tag. Corrections are welcome as issues.

## References

- M. R. Albrecht, L. Ducas, G. Herold, E. Kirshanova, E. W. Postlethwaite, M. Stevens, *The General Sieve Kernel and new
  records in lattice reduction*, EUROCRYPT 2019, Lecture Notes in Computer Science 11477, Springer, 2019, pp. 717–746. Software: <https://github.com/fplll/g6k>. <https://doi.org/10.1007/978-3-030-17656-3_25>
- C. Bachoc, G. Nebe, *Extremal lattices of minimum 8 related to the Mathieu group $M_{22}$*, J. reine angew. Math. 494
  (1998), 155–171. <https://doi.org/10.1515/crll.1998.004>
- J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, 3rd ed., Grundlehren 290, Springer, 1999.
  <https://doi.org/10.1007/978-1-4757-6568-7>
- J. H. Conway, D. B. Wales, *Construction of the Rudvalis group of order 145,926,144,000*, J. Algebra 27 (1973),
  538–548. <https://doi.org/10.1016/0021-8693(73)90063-X>
- W. T. Gan, J. P. Hanke, J.-K. Yu, *On an exact mass formula of Shimura*, Duke Math. J. 107 (2001), 103–133. <https://doi.org/10.1215/S0012-7094-01-10716-3>
- I. Gauvin, *Even unimodular ideal lattices of rank 88 over $\mathbb{Q}(\zeta_{115})$*, preprint, 2026. The
  four lattices are the Catalogue entries X139, X599, X4049 and X4969 (see the Catalogue below).
- G. Hiss, G. Malle, *Low-dimensional representations of quasi-simple groups*, LMS J. Comput. Math. 4 (2001), 22–63. <https://doi.org/10.1112/S1461157000000796>
- G. Hiss, G. Malle, *Corrigenda: Low-dimensional representations of quasi-simple groups*, LMS J. Comput. Math. 5 (2002),
  95–126. <https://doi.org/10.1112/S1461157000000711>
- G. Höhn, *The Conway–Wales lattice and the Rudvalis and Tits groups*, 2026. <https://arxiv.org/abs/2610.10553>
- C. L. Mallows, A. M. Odlyzko, N. J. A. Sloane, *Upper bounds for modular forms, lattices, and codes*, J. Algebra 36
  (1975), 68–76. <https://doi.org/10.1016/0021-8693(75)90155-6>
- G. Nebe, *Some cyclo-quaternionic lattices*, J. Algebra 199 (1998), 472–498. <https://doi.org/10.1006/jabr.1997.7163>
- G. Nebe, *An even unimodular 72-dimensional lattice of minimum 8*, J. reine angew. Math. 673 (2012), 237–247.
  <https://arxiv.org/abs/1008.2862> <https://doi.org/10.1515/crelle.2011.175>
- G. Nebe, N. J. A. Sloane, *A Catalogue of Lattices*. <https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/>
- R. Sakamoto, *Two extremal even unimodular lattices of rank 88*, 2026. <https://arxiv.org/abs/2609.15633>
- C. L. Siegel, *Berechnung von Zetafunktionen an ganzzahligen Stellen*, Nachr. Akad. Wiss. Göttingen Math.-Phys. Kl. II
  1969, 87–102.
- D. Stehlé, M. Watkins, *On the extremality of an 80-dimensional lattice*, Algorithmic Number Theory (ANTS IX), Lecture
  Notes in Computer Science 6197, Springer, 2010, pp. 340–356. <https://doi.org/10.1007/978-3-642-14518-6_27>
- J. Voight, *Quaternion Algebras*, Graduate Texts in Mathematics 288, Springer, 2021. Open access:
  <https://jvoight.github.io/quat.html> <https://doi.org/10.1007/978-3-030-56694-4>
- M. Watkins, *Another 80-dimensional extremal lattice*, J. Théor. Nombres Bordeaux 24 (2012), 237–255. <https://doi.org/10.5802/jtnb.795>