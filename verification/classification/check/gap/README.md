# Group facts, computed with GAP

Run with GAP 4 and the package CTblLib, for example `gap -q simple-group-orders.g < /dev/null`. Each `.out` is the output
of a run on 2026-12-31. These scripts are not part of `check/quick.sh`.

| script | what it computes | used in the paper |
|---|---|---|
| `simple-group-orders.g` | for each simple group in the list of fact F6: whether 29 divides the order, and every prime $p$ with $p^{a_p} \parallel \lvert T \rvert$ and $a_p \geq \mathrm{ord}_{29}(p)$; then some facts on $\mathrm{Ru}$, $2.\mathrm{Ru}$, $J_4$ from the character table library | Section 12, F6 |
| `atlas-facts.g` | facts about $\mathrm{Ru}$, $2.\mathrm{Ru}$ and $J_4$ from the character table library (maximal subgroups of order divisible by 29, character degrees) | Section 12 |
| `ru-order-29.g` | the elements of order 29 of $\mathrm{Ru}$: number of classes, centralizer order, $\lvert N_{\mathrm{Ru}}(P_{29}) \rvert$ | Section 12, F8 |
| `ru-modular.g` | for $p = 2,3,5,7,13,29$: the two faithful characters of degree 28 of $2.\mathrm{Ru}$ stay irreducible modulo $p$, and coincide only for $p=2$; 28a takes the value $i$; an element of order 24 has a fixed space of dimension 1 for 28a on its cyclic group (Schur index 1 over $\mathbb{Q}(i)$) | Section 12, the Rudvalis group |
| `group-facts.g` | the rational irreducible representations of $S=\mathrm{SL}_2(29)$, the 50 multisets of dimension 112 and the 12 without a fixed vector of an element of order 29 (R01, R03); the odd multiplicities in permutation characters of $\mathrm{PSL}_2(29)$ that give Schur index 1; the facts G1, F1–F3, F5, F7, F9 of Section 12 | Sections 3 and 12 |
