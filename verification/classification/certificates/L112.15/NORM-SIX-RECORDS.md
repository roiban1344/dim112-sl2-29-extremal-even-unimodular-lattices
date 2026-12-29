# Reading the norm-six completion record

The [final record](records/U15-NORM-SIX-FINAL-RECHECK.txt) includes an
earlier snapshot of several searches. Preserve its bytes when checking the
record digest. The final line, “All norm-six cases of the fixed marked
L112.15 are excluded”, refers to the following union of completed checks.

| Branch | Completed check |
| --- | --- |
| Zero order-three projection | [Pure positive](records/QUATERNION-FIXED-0.txt) and [pure negative](records/QUATERNION-FIXED-2.txt) components. The [mixed-component check](records/INVOLUTIVE-FIBERS-Q8-ZERO-UNBALANCED.txt) was made with the larger ambient bound and includes the required norm-six cases. |
| Nonzero projection, one signed component below six | The small signed-shell checks and four completed matches of the 2,096 positive norm-five source orbits. The zero-sum identity forces an equal split at norm six. |
| Projection four, exceptional signed fixed weights | The two `PPLUS0` and `PPLUS8` logs complete 56 cases each. |
| Projection four, general pass | Positive order `[0,7056)`, negative order `[0,18416)`. The two orders enumerate the same fixed shell by different residue keys. |
| Projection four, cases outside the general pass | The signed-norm equality and binary constraints divide the uncovered cases into categories 0, 2 and 3. Their completed ranges are respectively `[0,3440)`, `[0,2210)` and `[0,2233)`. Category 1 is empty. |

The position 7,056 marks the end of the **general pass** for the positive
order. The final exclusion uses the subsequent category checks for the
remaining cases. The `q8 m4`, `q8 m6`, `q8 order7` and
`q8 order29 balance` progress lines refer to earlier, alternative
norm-eight routes. The proof of norm eight uses the
[reflection](records/U15-Q8-ORDER29-REFLECTION-FINAL-RECHECK.txt) and
[triangle](records/U15-Q8-ORDER29-TRIANGLE-COMPLETION.txt) records instead.
