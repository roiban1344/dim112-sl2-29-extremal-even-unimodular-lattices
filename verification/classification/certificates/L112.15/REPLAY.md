# Verifying the L112.15 evidence

Run the commands below from `verification/classification`. The Gram matrix
and the marked generators in `lattices/L112.15/` are the fixed inputs. All norms are squared lengths and the
matrices act on rows.

## Exact matrix checks

```sh
sage -python certificates/L112.15/verification/check_matrices.py
```

The [matrix certificate](matrices/fixed-gram-bridge.json) uses integers and a
common denominator for the neighbour basis. The verifier uses Sage's exact
linear algebra. It checks the fixed input hashes, the index-29 sublattice
and its thirty-image cover, the marked action, the saturated signed bases,
the signed Gram forms, and the binary and mod-29 gluing. For each sign and
each difference $d=1$ or $d=2$, it checks that the paired image has index
$29^3$, that the three congruences characterize membership in that image, and
that the endpoint masks and reversal agree with the marked action. It also
recovers a norm-ten control in the paired coordinates.
[Expected output](records/U15-PORTABLE-MATRICES.txt)

The certificate carries the historical syndrome-file hashes as provenance.
The old runs record the hashes of those files and the triangle tables, and
the new verifier checks the masks as matrices. The historical logs do not
give separate hashes of the three congruence maps.

## Completed intervals and shell inputs

```sh
python3 certificates/L112.15/verification/check_records.py
```

This reproduces the two final norm-eight coverage transcripts and checks
the thirty norm-six log digests. In the norm-eight nonreflection branch,
[recorded-intervals.tsv](recorded-intervals.tsv) locates each of the 56
residue-interval logs and its two input files. Intervals are half-open.
The four `(5,5)` checks are listed separately in the
[completion record](records/U15-Q8-ORDER29-TRIANGLE-COMPLETION.txt).
The reflection branch is accounted for by its own
[completion record](records/U15-Q8-ORDER29-REFLECTION-FINAL-RECHECK.txt).

The separate `L112.15-shell-data-v3.tar.zst` contains the 15 members in
[shell-data.tsv](shell-data.tsv), totaling 2,108,155,200 bytes before
compression. They include the signed shells of norm five, seven stages of
signed norm-seven data, the signed norm-six and reflection norm-eight
inventories, and the two triangle tables. To verify the archive, place
it in the classification root and use a shell with pipeline error checking.

```sh
sha256sum -c certificates/L112.15/shell-archive.sha256
set -o pipefail
zstd -dc L112.15-shell-data-v3.tar.zst | \
  python3 certificates/L112.15/verification/check_shell_data.py
```

The streaming check reads all member bytes against the manifest and
requires no extraction. The two legacy Sage `.sobj` shell files are
preserved as bytes. Use the JSON certificate for the matrix checks, which
require no deserialization of those shell files.

## Rebuilding the fixed computations

The companion `L112.15-replay-v4.zip` has the original producers and
enumerators, small exact replay inputs, build commands, stage receipts and
the commands for all 56 recorded intervals. Its README records which
checks were repeated and which long computations remain for a full replay.
[How to read the norm-six completion record](NORM-SIX-RECORDS.md)

Independent human peer review remains pending.
