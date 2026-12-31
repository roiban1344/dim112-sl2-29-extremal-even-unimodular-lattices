# A complete run

`python3 verification/verify.py` (no options) on 2026-12-31.

| item | value |
|---|---|
| result | last line of [verify.log](verify.log): `PASSED: no vector of norm <= 8 in L112b …`; no `[FAIL]` line |
| time | 14,557 s (about 4 hours) on 4 cores that were shared with other jobs for part of the run |
| software | Python 3.13.18, numpy 2.5.3, gcc 13.3.0; Intel Xeon, Ubuntu 24.04 ([env.txt](env.txt)) |
| inputs | the files of this package, checked with `sha256sum -c` after the run |
| built files | [built.sha256](built.sha256) |

The programs then called the lattice L112b; since then, the name in their messages and some comment lines of the data files
have been changed, but no integer and no other line of the programs.
