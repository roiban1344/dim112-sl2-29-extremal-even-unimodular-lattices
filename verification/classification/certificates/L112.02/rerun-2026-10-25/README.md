# Re-run of route D, 2026-10-25

The full verification (`verification/verify.py --threads 3`, no other options) was run on a copy of this package with
the symbolic links dereferenced. Paths in [env.txt](env.txt) are written as `<research>` (the unpublished research files,
whose conda environment was used), `<work>` (the copy) and `<record>` (where the log was written).

| item | value |
|---|---|
| result | last line of [verify.log](verify.log): `PASSED: no vector of norm <= 8 in L112b (by the midpoint lemma, README §2); min L112b = 10.`; no `[FAIL]` line; exit status 0 |
| time | 2026-10-25 10:38:56 → 13:21:59 JST; 7 h 14 min CPU, 2 h 43 min wall, 2.5 GB memory peak (systemd journal) |
| software | Python 3.12.15, numpy 2.5.4, conda-forge gcc 15.3.0; Intel Core Ultra 9 288V, WSL2 ([env.txt](env.txt)) |
| inputs | sha256 of every input before and after the run: [inputs-before.sha256](inputs-before.sha256) = [inputs-after.sha256](inputs-after.sha256). They agree with [../SHA256SUMS](../SHA256SUMS) and [../assets.SHA256SUMS](../assets.SHA256SUMS). The list also contains the package's `SHA256SUMS`, which `verify.py` does not read |
| built files | [built.sha256](built.sha256): `kernels.so` and `enum_interval`, byte-identical to those of the 2026-10-20 run |
| comparison | the log agrees with the log of the 2026-10-20 run line for line, apart from timestamps and the progress lines of step 7 |

What this shows: the package, with inputs fixed by hash, passes every step of route D in this environment. What it does
not show: that `kernels.c`, `enum_interval.c` and the argument of [../README.md](../README.md) §2 are sound. Nobody has
reviewed them. The run used the same machine and the same conda environment as the 2026-10-20 run, so it is not an
independent check.
