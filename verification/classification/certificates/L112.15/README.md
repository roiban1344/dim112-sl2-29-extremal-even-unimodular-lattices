# L112.15 minimum and classification

Theorem 6.7 establishes minimum 10 for the fixed public Gram matrix. The matrix acts on row coordinates through the quadratic form (xGx^t). The Gram file has SHA-256 `26711d15aa3a0a96b44555f34fc80b3f4aeb70a84822f48a6cee8e91e37f6568`. Its norm-10 witness is in the same basis. The classification counts isometry classes with the stated symmetry.

- [Theorem 6.7 and classification](../../proof/ch6-minimum.typ)
- [Claims ledger](../../docs/claims.tsv)
- [Integer witness](../../lattices/L112.15/norm10.txt)
- [Algebraic reductions for norms 4, 6 and 8](reductions.md)
- [Verification guide, matrix certificate and shell archive](REPLAY.md)
- [Root-system argument for norm 2](norm2.md)
- [Order-three projection record for norm 4](records/ZERO-C3-ABSOLUTE-FOUR.txt)
- [How to read the norm-six completion record](NORM-SIX-RECORDS.md)
- [Norm-6 completion](records/U15-NORM-SIX-FINAL-RECHECK.txt)
- [Norm-8 reflection cases](records/U15-Q8-ORDER29-REFLECTION-FINAL-RECHECK.txt)
- [Norm-8 nonreflection cases](records/U15-Q8-ORDER29-TRIANGLE-COMPLETION.txt)
- [Triangle cover verification](records/FIXED-Q8-ORDER29-TRIANGLE-COVER-VERIFY.txt)
- [Lean transcript comparison for the established (W_b^2) reduction](records/B13-LEAN-EXTREMAL-CORE-FINAL-CHECK.txt)

The verification guide gives commands for checking the exact matrices,
the completed interval records and the separate archive of shell data.
The ledger follows U15 and U14 into F03. The twelve Wb² lattices of
the lower bound F01 have a separate [evidence index](../Wb2/AUDIT-INDEX.md).

From the draft root, `python3 check/check.py` verifies the integer witness and recomputes the kissing number from the extremal theta series. `python3 check/claims.py` validates the dependency graph and refreshes the ledger diagram. Human peer review remains pending.
