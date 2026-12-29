# GAP recomputations for Chapter 5, Part III

Run with GAP 4 and the package CTblLib, for example `gap -q simple-group-orders.g < /dev/null`. Each `.out` is the output
recorded on 2026-10-25. These scripts are not part of `check/quick.sh`.

| script | what it computes | used in |
|---|---|---|
| `simple-group-orders.g` | for each simple group in the list of fact F6 of Chapter 5: whether 29 divides the order, and every prime $p$ with $p^{a_p} \parallel \lvert T \rvert$ and $a_p \geq \mathrm{ord}_{29}(p)$; then some facts on $\mathrm{Ru}$, $2.\mathrm{Ru}$, $J_4$ from the character table library | Chapter 5, F6 |
| `atlas-facts.g` | facts about $\mathrm{Ru}$, $2.\mathrm{Ru}$ and $J_4$ from the character table library (maximal subgroups of order divisible by 29, character degrees) | Chapter 5, Part III |
| `ru-order-29.g` | the elements of order 29 of $\mathrm{Ru}$: number of classes, centralizer order, $\lvert N_{\mathrm{Ru}}(P_{29}) \rvert$ | Chapter 5, F8 |
