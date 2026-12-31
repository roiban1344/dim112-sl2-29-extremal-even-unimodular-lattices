# The matrices and the norm-8 records of L112.15

The paper proves that the lattice with Gram matrix [`lattices/L112.15/gram.txt`](../../lattices/L112.15/gram.txt) has
minimum 10. The search programs and the logs of the searches at norms 4 and 6 are in
[`L112.15-search/`](../../../L112.15-search/); this directory holds the fixed matrices and the logs of the searches at
norm 8. Run the commands from `verification/classification`. Norms are squared lengths and matrices act on rows.

```sh
python3 certificates/L112.15/verification/check_matrices.py     # needs Sage
python3 certificates/L112.15/verification/check_records.py
```

- `check_matrices.py` checks [`matrices/fixed-gram-bridge.json`](matrices/fixed-gram-bridge.json) exactly: the hashes of
  the lattice files, the sublattice of index 29 and the cover of L by its thirty images, the group action, the bases of
  the two eigenspaces and their Gram matrices, the gluing modulo 2 and 29, and, for each sign and each difference 1 or
  2, that the paired image has index 29³ and is given by the three congruences used in the searches. It also recovers a
  vector of norm 10. The expected output is [`records/MATRICES.txt`](records/MATRICES.txt).
- `check_records.py` checks that the logs in [`records/`](records/) cover every case at norm 8 and end with a complete
  exclusion: the reflection-symmetric patterns ([`REFLECTION-COVERAGE.txt`](records/REFLECTION-COVERAGE.txt)) and all
  others ([`TRIANGLE-COVERAGE.txt`](records/TRIANGLE-COVERAGE.txt)). [`recorded-intervals.tsv`](recorded-intervals.tsv)
  lists the 56 residue intervals (half-open) with their logs and input files.

[`shell-data.tsv`](../../../L112.15-search/search/shell-data.tsv) lists the 15 shells and tables that the searches read,
with sizes and SHA-256 values (2.1 GB in all, not distributed). `L112.15-search/replay/run.sh` rebuilds them.
