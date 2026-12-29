# enum-v2: changes against the enumerator of the recorded runs

*Not reviewed by a person.* The T, N and C runs were repeated with this binary; see "Re-run" below.

`enum.c` is a corrected version of [`../recorded/enum/2026-10-22-sl29-enum.c`](../recorded/enum/2026-10-22-sl29-enum.c), the source of
the binary that ran every recorded T, N and C job (sha256 `dc9354d3…`). The recorded source, driver and binary are
unchanged and remain the record of what those runs executed. The discrepancies D1–D12 are those listed in §A.3 of
the [appendix](../../../paper/sections/appendix-enumeration.typ). Line numbers `old:N` refer to the recorded source.

**What did not change.** The search: `run_enum`, `next_sib`, `reset_state`, `set_target`, the centre update in
`enter`, the GSO computation (moved into `gso_compute`, same operations in the same order), the acceptance test
`lk <= (double)R + 0.5`, the leaf tests in integer arithmetic, the record format of T (`uint64`, `code << 8 | norm`),
the output line of C (`key r2 hit nodes secs`), the result line of N and the output of D. No floating-point
operation was added to, removed from or reordered in the path that the error lemma (§A.2) and the virtual run of §A.3
describe. The only new floating-point operations are outside that path: the residual check of an `EEUL_GSO` file (D9,
long double, after the values are read and never written back) and the old sign-halving test `ld[k+1] == 0.0`, which
is now evaluated as a check only (D2). See "Floating point" below.

## Per discrepancy

| | recorded code | enum-v2 |
|---|---|---|
| D1 | old:3–5 says no point is dropped as long as the error stays below 0.5 | **Comment corrected** (lines 8–16): acceptance is `lk <= R + 1/2`; that a run visits every genuine point is Theorem A.6, which needs Lemma A.2 for the specific inputs, the lemmas on the search tree and [A1]–[A4]. No code change. |
| D2 | old:101 sign halving decided by `ld[k+1] == 0.0` | **Fixed.** `onlyup[k] = symm && zabove[k]`, where the integer flag `zabove[k]` ("all coordinates above level k are 0") is set in `enter` from `zabove[k+1]` and `y[k+1]`. `run_enum` refuses `symm = 1` unless every `wt[k]` is `+0.0`. The old test is kept as a check: if `zabove[k] != (ld[k+1] == 0.0)` the run stops with an error. With target `+0.0` both are equal (Lemma A.5), so the visiting order is unchanged, and the check turns any violation of Lemma A.5 into a stop instead of a different tree. |
| D3 | old:241–246 checkpoint read with 5 of 6 fields, no job identification | **Fixed.** Line 1 of the checkpoint is unchanged (`pidx off nsol nfloat nodes total`, so the driver's `merge` still reads it). Line 2 is a run identifier: `id enum-v2 <version> mode=T n R K j J input_sha256 gso_sha256 prefixes prefix_sha256`, where `gso_sha256` is the sha256 of the GSO in the text format of mode D (equal to the sha256 of an `EEUL_GSO` file written by mode D) and the last two fields come from the counting run. On restart both lines must parse completely, line 2 must equal the identifier of the current job, the total must equal the counting run's, `off = 8 · nsol`, and the output file must be at least `off` bytes long; otherwise the run stops. A checkpoint of the recorded binary (one line) is rejected. |
| D4 | old:175–178 temporary checkpoint renamed without `fsync` | **Fixed.** Checkpoints and progress files are written to `<file>.tmp`, flushed, `fsync`ed, renamed, and the directory is `fsync`ed. Write errors of the checkpoint and of the T output (`fwrite`, `fclose`) stop the run. |
| D5 | old:296–300 C restart counts output lines in 256-byte chunks | **Fixed.** All targets are read first. On restart each output line must end with a newline, have 5 fields, and carry the key and radius of the target on the same line; a last line without newline (a write cut by a crash) is dropped and the file truncated to the last complete line; more lines than targets, lines after a hit, or a mismatch stop the run. An output file `out.txt` is accepted only with its sidecar `out.txt.id` (`id enum-v2 … mode=C n input_sha256 targets_sha256 targets gso_sha256`) equal to the current job's. Lines have no length limit. Each output line is `fsync`ed. |
| D6 | old:304 a malformed target line ends the loop silently; progress always `running` (old:318) | **Fixed.** The target file is parsed strictly before any search: each line must end with a newline and have exactly 2 + 2n tokens (key ≤ 127 characters, radius an integer ≥ 0, n finite decimals read with `strtod`, n integers); anything else stops the run with exit status 2 and the line number. At the end the progress file is rewritten with `"state": "finished"`, `done`, `targets`, `stopped_at_hit` and the sha256 of the targets, the input and the GSO. `strtod` is the conversion `fscanf("%lf")` uses; on all 13,461 recorded target lines (12,426 targets and the 1,035 of the control) the two readings give bit-identical values (`tests/parse-check.c`). |
| D7 | old:323 no further targets after a hit | **No code change, documented** (by design: one hit decides the lattice). A restart of a job that already ended at a hit now stops at once instead of continuing after the hit. `stopped_at_hit` in the progress file says which case occurred. |
| D8 | old:275 `(long long)s` of a 128-bit value | **Fixed.** The value is checked against the `long long` range before the cast; out of range stops the run. In T a leaf norm `< 1` (impossible for a positive definite G) stops the run instead of being stored. |
| D9 | old:54–60 GSO file not checked against G | **Partly fixed.** The binary also computes the GSO from G, prints the file's sha256 and whether the file equals the computed GSO bit for bit, and stops if max \|G − M diag(r) Mᵀ\| (long double) exceeds 10⁻⁶ (1 + max \|G\|), i.e. if the file belongs to another Gram matrix. Soundness still rests on the exact check of E = G − G̃ in the error lemma (§A.2), not on this test. |
| D10 | old:225, 230, 290 no check of n ≥ 1, `atoll`/`atoi` unchecked, R < 0 accepted | **Fixed.** n must satisfy 1 ≤ n ≤ 64 in every mode; G (and b in C) must be symmetric; in T the residues P must lie in 0..28; inputs must end exactly after the expected matrices (N and D also accept a T or C input). Arguments are parsed with full-string checks: T requires 0 ≤ R ≤ 255, 1 ≤ K ≤ n − 1, J ≥ 1, 0 ≤ j < J; N requires 0 ≤ R ≤ 2⁴⁰. Errors exit with status 2. |
| D11 | old:9 "top non-zero coefficient" | **Comment corrected**: "the non-zero coordinate of largest index is positive". No code change. |
| D12 | old:258 production and counting runs compared by the number of prefixes only | **Fixed.** Both runs hash the sequence of prefixes (`y[n−1..n−K]` as 64-bit integers, in visiting order) with sha256; the production run stops with an error unless the hash equals the counting run's. The hash is in the run identifier, the progress file and the final log line, so the four parts can be compared (`check-runs.py` does). |

## Other changes

- Messages are in English. The log lines differ from the recorded ones (`GSO read from file: …` instead of
  `GSO をファイルから読んだ: …`, `T: … prefixes P (N nodes to count) … resume r`, `done: solutions …`), so log
  checks written for the recorded runs must be adapted; `check-runs.py` checks the new records.
- `EEUL_CKPT_INTERVAL` (seconds, default 600 as before) sets how often T writes a checkpoint. It only changes when a
  checkpoint is written, never what is visited (Lemma A.8); the tests use 1 s to force restarts.
- The T and C progress files carry more fields (version, hashes); the fields read by the driver are unchanged.
- Known and left as is: after a T restart the `nodes` counter is the checkpoint's value plus the nodes walked
  again above the split level while skipping finished prefixes, so it is slightly larger than in an uninterrupted
  run. It is informational only.

## Floating point

The search loop is the same source text as `old:122–148`, except that `run_enum` first checks that the target is
`+0.0` when `symm = 1` (comparisons only). `enter` performs the same operations on `ps`, `ctr`, `Bst`, `y`, `dx`,
`ddx` in the same order; it additionally sets the integer `zabove[k]` and compares it with `ld[k+1] == 0.0`, a
comparison that does not change any value. Hence the virtual run X(y) of §A.3 and the hypotheses `PathOK`, `WtOK`
of the error lemma describe enum-v2 exactly as they describe the recorded binary, under the same assumption [A1]
(GCC keeps the source order of operations under `-fno-fast-math -ffp-contract=off`). The disassembly of the
enum-v2 binary has no FMA instruction (`objdump -d enum | grep -cE 'vfn?m(add|sub)'` gives 0). As for the recorded
binary, that GCC preserves the order of every operation was not checked instruction by instruction. The equality
of outputs below is a test, not a proof of that.

## Build and hash

```
gcc -O3 -march=native -fno-fast-math -ffp-contract=off -o enum enum.c -lm
```

with gcc (Ubuntu 15.2.0-16ubuntu1) 15.2.0 on the machine of the recorded runs (Intel Core Ultra 9 288V,
`-march=native` = arrowlake-s) gives sha256 `1d2c6fef69c112658a94eec1493bc1aca03ace9ee0dae7dfbacf06ccd5e14cef`, the
same whether the source is given by a relative or an absolute path. The file name `enum.c` is stored in the ELF symbol
table, so the source must keep this name for the same hash. In the same recorded source, built with the
same command, gave the recorded binary byte for byte (`dc9354d3…`).

## Driver

The recorded driver (`../recorded/enum/2026-10-22-sl29-verify-a.py`) is not needed to run enum-v2. The re-run called the binary directly on the published inputs and targets; `../rerun/RECORD.json` and the `record*.json` files give each command.

## Tests

See [tests/README.md](tests/README.md).

## Re-run

All T, N and C runs were repeated with this binary on the machine of the recorded runs (53.8 CPU hours; records in
[`../rerun/`](../rerun/)). The four T
outputs have the sha256 of the recorded ones and the same node counts. N at R = 232 gives `hit=-1` with the same node
count. All 12,426 C targets have no hit, and on every line of every target file, the control included, the key, the
radius, the hit and the node count equal the recorded run. `check-runs.py` passes on the records (the commands are in its docstring). Equal outputs are a
test of the two binaries against each other. They do not show that the enumeration is complete, which is the subject of
§A.3 of the appendix.
