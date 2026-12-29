# Status of each claim

The classification gives exactly **15 isometry classes** for the stated symmetry (F03). Theorem 6.7 establishes minimum 10 for L112.15. The independent audit checked the candidate-completeness steps behind F02, including A04 and B01. For L112.02 the [independent shell and gluing audit](certificates/L112.02/AUDIT-INDEX.md) supplies the evidence for A09. For the $W_b^2$ lower bound it used the saved completed runs and independently checked the reduction and the traversal and numerical bounds. The lattice theorems were rebuilt in Lean and their stated types and axioms matched the distributed list. The exhaustive enumeration facts are hypotheses of those Lean theorems. Human peer review remains pending.

Sections 4–6 retain the earlier audit history, including the requirements recorded at that time. See the current claims ledger and [L112.15 proof and recorded evidence](certificates/L112.15/) for the disposition of the last candidate. The [Wb² audit index](certificates/Wb2/AUDIT-INDEX.md) connects its five Lean hypotheses to the archived enumeration inputs and completed run records.
Research-side registry ids (`C-…`) are given for the maintainers; they are not needed to read this page.
The same claims, with their dependencies, are in machine-readable form in [docs/claims.tsv](docs/claims.tsv)
(checked by `python3 check/claims.py`, which also writes the graph [docs/proof-graph.mmd](docs/proof-graph.mmd)).

| label | meaning |
|---|---|
| **proof** | a written argument (in `proof/` or in the cited source) |
| **computer-assisted proof** | a written reduction plus an exhaustive computation with rigorous error control, re-runnable from distributed data |
| **computed** | an exact or floating-point computation, not yet a proof in the sense above (e.g. no error bound, or certificates not yet published) |
| **cited** | a statement taken from the literature, checked in the source |
| **open** | undecided |

**No step has had independent human review.** On 2026-10-24 four AI audit sessions that had not written the material went
through every step; their findings and the repairs are in §5. A computation is called *exact* only when done in integer or
rational arithmetic; vectors found by floating-point or sieving methods are always re-checked in integers.

Notation: $S \cong \mathrm{SL}_2(29)$; the lattices are `L112.01` … `L112.15`, written $L_{112}^{(k)}$ in formulas;
$W_a$, $W_b$, $R_{28}$, $P_{56}$, $U_{112}$, $P_{112}$ are the irreducible $\mathbb{Q}S$-modules of Chapter 1.

## 0. What everything depends on

- The classification of finite simple groups, through the main theorem and tables of Hiss–Malle (2001, corrigenda 2002):
  used for $\mathrm{Aut}(L) = N_{\mathrm{Aut}}(S)$ (§3). The published Appendix F of the $L_{112}$ paper also uses the
  Schreier conjecture; the version for the twelve $W_b^2$ lattices (Theorem 5.14 of Chapter 5) avoids it.
- Eichler's mass formula for maximal orders (Voight, *Quaternion Algebras*, Main Theorem 26.1.5, eq. 26.1.8, p. 432): class number
  one of the icosian order, step 1.9.
- The mass formula of Gan–Hanke–Yu (Duke Math. J. 2001, Prop. 9.3/9.4) for unimodular quaternionic Hermitian lattices:
  the genus of eight classes, step 1.7.
- Nebe, *Some cyclo-quaternionic lattices* (1998): the 56-dimensional lattices $L_{56,2}(\mathfrak{M})$,
  $L_{56,2}(\tilde{\mathfrak{M}})$, $L_{56,6} = L_{56,2}^{(2)}(\tilde{\mathfrak{M}})$.
- The extremality certificate of $L_{112} =$ L112.01 (first repository, not yet reviewed).
- Lattices over hereditary orders: Voight Prop. 21.3.7, Thm. 21.5.1, 21.5.3; Reiner, *Maximal Orders*, §39 (the maximality of $\mathbb{Z}_p S$ for $p \nmid \lvert S \rvert$ is proved in ch. 6 §6.1).

## 1. Reduction to finitely many lattices

Let $S \cong \mathrm{SL}_2(29)$ (or $\mathrm{PSL}_2(29)$) act on an extremal even unimodular lattice $L$ of dimension 112,
$V = L \otimes \mathbb{Q}$.

| step | statement | label | where | registry |
|---|---|---|---|---|
| 1.1 | $V$ is one of 12 $\mathbb{Q}S$-modules (direct sums of $W_a$, $W_b$, $R_{28}$, $P_{56}$, $U_{112}$, $P_{112}$) | proof (Nebe's type bound for an element of order 29, Hermite's inequality with Blichfeldt's bound) + computed input (character table, GAP/CTblLib) | [ch. 1–2](proof/ch1-2-modules.typ) | C-112-sl29-twelve-shapes, C-112-sl29-map-order29-only |
| 1.2 | $W_a \oplus P_{56}$, $W_a \oplus R_{28}^2$, $W_b \oplus P_{56}$, $R_{28}^2 \oplus P_{56}$: $L = L_1 \perp L_2$, not extremal | proof + computed input (composition factors mod $p$ distinguished by traces) | ch. 1–2 | C-112-sl29-orthogonal-shapes-out |
| 1.3 | $W_a \oplus W_b$: only orthogonal sums | proof (Goursat) | ch. 1–2 | C-112-sl29-wa-wb-orthogonal |
| 1.4 | $R_{28}^4$, $P_{56}^2$, $W_b \oplus R_{28}^2$: all lattices listed (2 + 2 + 1 classes), none extremal | proof (two-block hereditary-order lemma, repaired 2026-10-24; $\Lambda_1 \cong \mathbb{Z}^4$, $\mathcal{O}_K^2$) + computed (short vectors, checked in integers) | ch. 1–2 | C-112-sl29-r28x4-out, -p56x2-out, -wb-r28-out, C-112-sl29-hereditary-reduction |
| 1.5 | $\mathrm{PSL}_2(29)$ acting irreducibly: no even unimodular lattice | proof + computed input (the composition factors of the reductions modulo 29; that the reduction of the second lattice of the local chain is uniserial was checked by MeatAxe, 2026-10-24) | ch. 1–2 | C-112-psl2-29-irr112-out |
| 1.6 | $W_a^2$, $W_b^2$: every invariant lattice is $B_0 \otimes \Lambda$, $\Lambda$ a rank-2 Hermitian lattice over the commutant's maximal order | proof (first repository, Supplement §S6, for $W_a^2$) + computed input (group-ring image is the full endomorphism order mod $p$); for $W_b^2$ the same argument in outline only: the 28-dimensional Morita duality and the local-global step were subsequently checked in the independent audit (B01) | Supplement §S6; [ch. 3](proof/ch3-morita.typ) | C-112-sl29-invariant-is-tensor |
| 1.7 | $W_a^2$: the genus of $\Lambda$ has 8 classes | cited (GHY01 Prop. 9.3/9.4; the statement is checked in the source) + computed (Kneser neighbors, exact; eight classes with distinct invariants; their masses add up to 157/640). The independent audit checked the genus, normalization and total mass (A02–A04) | Supplement §S6; [ch. 4](proof/ch4-wa2.typ) | C-112-sl29-genus-8 |
| 1.8 | $W_b^2$: 231 classes (maximal totally isotropic subspaces of the 29-adic discriminant module, 25,260 planes, orbits of $\mathcal{O}^\times \wr S_2$) | computed (the finite count: 25,260 planes, 231 orbits, exact) + outline (two-chain lemma of ch. 1–2). The independent audit checked that every invariant lattice of type $W_b^2$ gives such a plane — self-duality of the Hom lattice, and $\Lambda \cong \mathcal{O} \perp \mathcal{O}$ via Hermite's bound, a vector of norm 1 and an orthogonal splitting (G03; written out in ch. 3 and ch. 5 on 2026-10-25, not yet reviewed) | ch. 1–2, [ch. 3](proof/ch3-morita.typ), [ch. 5](proof/ch5-wb2.typ) | C-112-sl29-hereditary-reduction |
| 1.9 | $U_{112}$: exactly 92 even unimodular lattices up to $S$-isomorphism | proof (commutant, class number one via Eichler, local types over hereditary orders, reduction to $L(x)$, Burnside count: 92 orbits, 88 of size 60 and 4 of size 30) + computed inputs; new write-up checked by two AI audits (the self-duality condition $X^\sharp = Xs$ in Proposition 6.4 corrected on 2026-10-25) | [ch. 6](proof/ch6-irreducible.typ) | C-112-sl29-u112-eichler-only, C-112-sl29-u112-92 |

## 2. Deciding each candidate

| $\mathbb{Q}S$-module | candidates | extremal | non-extremal ones | extremal ones |
|---|---|---|---|---|
| $W_a^2$ | 8 classes | 2 (L112.01, L112.02) | explicit vectors of norm $\leq 8$, checked in integers (computed; [classification/Wa2](classification/)) | L112.01: **computer-assisted proof**, published certificates and paper (first repository; not reviewed). L112.02: **computer-assisted proof**. The [independent audit](certificates/L112.02/AUDIT-INDEX.md) checked the gluing, both minimum and norm-eight shells, and the complementary cosets through norm ten. |
| $W_b^2$ | 231 classes | 12 lattices (18 classes, paired by the outer automorphism of $S$) | explicit vectors (computed, checked in integers; [classification/Wb2](classification/)) | **computer-assisted proof** using archived complete runs. The written reduction uses five enumeration facts. Lean verifies the deduction from those facts and the numerical bounds. The [Wb² audit index](certificates/Wb2/AUDIT-INDEX.md) identifies the inputs, completed outputs, and the traversal and execution assumptions. |
| $U_{112}$ | 92 classes up to $S$-isomorphism | 1 (L112.15) | 64 classes by vectors of norm 8 in fixed sublattices (60 of an element of order 5, 4 of an involution); the other 28 form 14 isometric pairs (outer automorphism of $S$), and 13 pairs have vectors of norm 8 found by lattice sieving — checked in integers (computed). The 64 vectors (in the original coordinates) and the 14 integral isometries are in [classification/U112](classification/) (checked by `python3 classification/check.py`) | **L112.15: minimum 10.** Theorem 6.7 and the complete recorded exclusions of norms 2, 4, 6 and 8. |

Registry: C-112-genus-class1-open, C-112b-verify-d, C-112-sl29-wb2-213-out, C-112-sl29-wb2-12-extremal, C-frame-coset-reduction,
C-112-sl29-u112-64-out, C-112-sl29-u112-13-out, C-112-sl29-u112-18-open.

## 3. Automorphism groups and non-isometry

| statement | label | where | registry |
|---|---|---|---|
| $\mathrm{Aut}$(L112.01) $= N(S)$, order 1,169,280 | proof modulo CFSG (Appendix F of the $L_{112}$ paper, not reviewed) + exact computations | first repository §8, App. F | C-112-aut |
| $\mathrm{Aut}$(L112.02) $= N(S)$, order 292,320 | proof modulo CFSG (Appendix F transferred, lattice-specific inputs recomputed) + exact computations | [ch. 7](proof/ch7-distinct.typ) §7.5 | C-112b-symmetry |
| $\mathrm{Aut}(L) = N(S)$ for L112.03–14; $E(\mathrm{Aut}\, L) \not\cong 2.\mathrm{Ru}$ (via the Rudvalis lattice) | proof modulo CFSG (Theorem 5.14 and Corollary 5.17 of [ch. 5](proof/ch5-wb2.typ), Part III; not yet reviewed) + exact computations (centralizers; realization / non-realization of the outer automorphism checked frame-free for all twelve, 2026-10-24) | ch. 5, ch. 7 | C-112-wb2-thm1, C-112-wb2-aut-all, C-224-ru-none |
| L112.01 $\not\cong$ L112.02 (centralizers of orders 48 and 12) | proof (given the above) | ch. 7 | C-112-not-sl2-5 |
| L112.03–14 pairwise non-isometric and $\not\cong$ L112.01, .02 | proof + exact computation ($S$-commuting isometries between the 12 lattices: 162 distinct cases: 132 cross cases including the outer twists, 6 self-twisted cases and 24 positive controls; enumerated in floating point and re-enumerated in exact rational arithmetic with input hashes on 2026-10-25; saturation of the Hom lattices checked) | ch. 7 | C-112-sl29-wb2-12-distinct |
| L112.15 $\not\cong$ L112.01–14 | proof (given the above) | ch. 7 | C-112-sl29-u112-18-not-known |

The group generated by the published generators has the stated order (GAP, `check/group_order.py`); that it is the whole
automorphism group is the written argument above.

## 4. Audit items recorded in the preliminary release

Items marked G refer to the audit of 2026-10-25 (§6). The original review questions are retained for provenance. A04 and B01 have since been independently checked. The recorded Wb2 computation and its numerical and traversal bounds were also checked in the scope stated above.

1. **L112.15** (G01) is resolved by Theorem 6.7. The minimum is 10.
2. **$W_a^2$ genus** (G02): write out the application of the Gan–Hanke–Yu mass formula to this genus (the field
   $\mathbb{Q}(\sqrt{29})$, the definite quaternion algebra, rank 2, the maximal order, the self-duality condition, the
   local factors and the normalization), derive the total mass 157/640 independently, and confirm that the eight
   automorphism groups are the full ones. Written up in [Chapter 4](proof/ch4-wa2.typ) (2026-10-25; Gan–Hanke–Yu Prop. 9.4, total mass
   $2^{-4}\zeta_K(-1)\zeta_K(-3) = 157/640$); its data (`classification/Wa2/`) to be published, and to be reviewed. The application and normalization have since been independently checked for F02.
3. **$W_b^2$ local–global step** (G03): show that every invariant lattice of type $W_b^2$ corresponds to one of the
   25,260 Lagrangian planes (duality on the Morita factor, self-duality of the Hom lattice,
   $\Lambda \cong \mathcal{O} \perp \mathcal{O}$ via Hermite's bound), independently of the orbit count. Written out in
   [Chapter 3](proof/ch3-morita.typ) and [Chapter 5](proof/ch5-wb2.typ) (2026-10-25); to be reviewed.
4. **Certificates** (G04). Added 2026-10-25, not reviewed: the $W_b^2$ data and the L112.02 package in
   [certificates/](certificates/), with `manifest.json`. Still to do: positive controls for the N mode and for a
   case (i) search at radius 232, a fixed-environment re-run, and the rest of this item. The item: publish the $W_b^2$ data (table, per-lattice targets and results, enumerator with build line
   and toolchain, run records, positive controls) and the L112.02 package; `certificates/theorem_code_map.md` linking
   each hypothesis of the reduction to the data; the enumerator's invariants (zigzag order, lazy center updates, sign
   halving, splitting, restarts) and integer bounds written out and checked; `check/proof.sh`.
5. **Candidates and witnesses** (G05): done in [classification/](classification/) on 2026-10-25 — every candidate of
   the 12 module types with its disposition, an integer vector of norm $\leq 8$ in the original coordinates for each
   excluded one, and integral isometries for the paired candidates; `python3 classification/check.py` (standard library,
   about a minute) ends with `ALL CANDIDATES ACCOUNTED FOR`. It checks the witnesses and the bookkeeping, not that the
   lists of candidates are complete (that is the content of Chapters 1–6).
6. **Group theory** (G06): match each use of Hiss–Malle (tables and corrigenda), of the generalized Fitting subgroup
   argument, of the exclusion of $2.\mathrm{Ru}$ and of Appendix F of the $L_{112}$ paper to the theorem or table row
   used; re-run the exact enumerations of §3 with input hashes.
7. Chapters 3, 4, 5 and the appendix of `proof/` exist as drafts (2026-10-25) and need review (Chapter 5, Part III,
   contains $\mathrm{Aut}(L) = N(S)$ for the $W_b^2$ lattices, Theorem 5.14 and Corollary 5.17); Chapter 8 (the structure
   of the fourteen) and a single PDF are to follow.
8. Lean 4 package: the twelve $W_b^2$ theorems `L112.03_extremal … L112.14_extremal` (deduction from the five
   enumeration facts; data identities and the numerical error bound by `native_decide`) exist in the research
   repository; L112.01's formalization is in the first repository; L112.02 will get the abstract deduction only (its
   proof style differs: two lattices glued modulo 2).
9. Later: Gram matrices on bases of minimal vectors; Nebe–Sloane `.std`, Magma, PARI and JSON forms of each lattice.
10. Human review of everything; in particular of Appendix F / Theorem 5.14 (CFSG-based), ch. 6 §6.3–6.4, the error lemma
    and the enumerator.

## 5. The audit of 2026-10-24

Four AI sessions audited the steps without having written them. No conclusion changed. Repaired or clarified:

| # | step | finding | repair |
|---|---|---|---|
| F1 | ch. 6, Lemma 6.3 | Nakayama's lemma at $\mathfrak{p} = (\sqrt 5)$ needs the group-ring image to be a $\mathbb{Z}_5[\sqrt 5]$-module; the computation only gave $\Lambda + \sqrt 5\,\Gamma = \Gamma$ | the class sum of an order-5 class acts by $29(1-\sqrt 5)/2$, whose $\sqrt 5$-coefficient is a 5-adic unit, so $\mathbb{Z}_5[\sqrt 5]$ lies in the image (GAP) |
| F2 | ch. 6, §6.3 | $29 = \mathfrak{q}_1 \mathfrak{q}_2$: the two local computations do not by themselves give $\Lambda_{29} = \Gamma_{\mathfrak{q}_1} \times \Gamma_{\mathfrak{q}_2}$ | Goursat's lemma: the simple quotients $M_2$, $M_{26}$ and $M_8$, $M_{20}$ are pairwise non-isomorphic |
| F3 | hereditary-order lemma (steps 1.4, 1.5, 1.8) | the earlier proof assumed that the reduction of the second lattice of the chain is uniserial without argument, and used "$A + J = A + J^2$", false in general | repaired statement with both hypotheses (the second follows from duality); for $P_{112}$ checked directly (MeatAxe) |
| F4 | $W_b^2$ certificate | numeric budget evaluated with an earlier form of the error lemma (checked term by term to be safe); toolchain of the enumerator not recorded; two positive controls missing | the numerical bound is now formalized in Lean (2026-10-25); the rest to be redone and recorded with the certificate release |
| F5–F6 | ch. 6 | left/right ideal; missing sentences; three "recalled" facts | rewritten with references (five references still marked "to check", §4) |
| F7 | step 1.7 | mass formula labelled "recalled" although the Supplement cites GHY01 correctly | relabelled "cited"; its application is item G02 of §6 |
| F8 | step 1.1 | the "involution theorem" (a sketch) is not needed; Schur indices exact, not bounds | ch. 1–2 written as a proof that uses only the element of order 29 |
| F9 | ch. 1–2, orthogonal types | the case $p \nmid \lvert S \rvert$ (group ring maximal, Brauer characters = ordinary characters) was not stated | one sentence added |
| F10 | construction/ | "min $C \geq 10$ by Nebe's Cor. 4.6" — true, but the certificate uses a certified enumeration instead | wording fixed |
| F11 | terminology | "shape", "equivariant isometry" and similar non-standard terms | replaced ("module type", "isomorphic as $\mathbb{Z}S$-lattices") |
| F12 | $\lvert \mathrm{Aut} \rvert$ for L112.03–06, .13, .14 | non-realization of the outer automorphism rested on an unproved claim; six enumerations were missing | the six cases computed (0 candidates; control found) |
| F13 | ch. 7 | "exact enumeration (qfminim)" overstated: qfminim is floating point | all cases re-enumerated in exact rational arithmetic; wording fixed |
| F14 | ch. 7, Theorem 1 | the Schur index 2 of $\chi$ was inferred from the Frobenius–Schur indicator alone | Brauer–Speiser theorem cited |
| F15 | ch. 7, §7.5 | the dependence of the published Appendix F on the Schreier conjecture, and the scan of Table 3 for $2.A_n$, were not stated | stated |

The audit reports are kept by the maintainers and summarized in [history/](history/).

## 6. The audit of 2026-10-25

A second AI audit (research side) separated each claim from its evidence. It confirmed by recomputation, among other
things, the sieve on module types (50 → 12), the eight $W_a^2$ Gram matrices and three norm-8 witnesses, the 25,260
planes in 231 orbits, the integer identities of the twelve $W_b^2$ certificates and their Lean data, the 92 $U_{112}$
Gram matrices and the 13 norm-8 witnesses. Its open items G01–G06 are §4.1–4.6. G07 was an error in the text: in
Proposition 6.4 the self-duality condition for the form $b_s(x, y) = b_0(xs, y)$ is $X^\sharp = Xs$, not
$X^\sharp = X s^{-1}$ (the computations used the correct form); corrected on 2026-10-25.
