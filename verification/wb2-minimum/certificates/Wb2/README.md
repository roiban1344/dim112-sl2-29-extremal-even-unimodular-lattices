# Extremality of L112.03–L112.14: inputs, runs and checks

[日本語](README.ja.md)

**This is not a published proof.** It is the material behind the claim that the twelve lattices L112.03–L112.14
(type W_b²) have minimum 10: the inputs, the enumerator, the records of the runs, and checks that connect them. What it
does and does not establish:

- The extremality of each lattice reduces, by Lemma 5.7 of Chapter 5, to five statements about vectors of the
  56-dimensional lattice B₀: hN, hT1, hT2, hT3 and hC ([theorem_code_map.md](theorem_code_map.md)). The reduction is
  formalised in Lean (`lean/`), with these five statements as hypotheses.
- The five statements come from exhaustive enumerations (modes T, N and C of the enumerator). The outputs here are
  **records of what the program printed, not certificates**. That a run visits every vector it has to visit is proved
  by hand in §A.3 of the appendix ([../../paper/wb2-extremality.pdf](../../paper/wb2-extremality.pdf)), and that proof has not been reviewed by a person.
- The checks here (`code/verify/v5_wb2_links.py`) confirm that the records, the inputs and the Lean data fit together.
  They do not repeat the enumerations. To check the five statements independently, one has to enumerate again (about
  51 CPU hours with this enumerator) or prove the completeness of an enumeration.

## Files

Paths are relative to this directory. The release assets (109.3 MB) are fetched into `assets/` by
`bash code/verify/fetch.sh` and listed with their sha256 in [assets.SHA256SUMS](assets.SHA256SUMS).

| Path | Contents |
|---|---|
| `inputs/T116.in` | Gram matrix G_T of B₀ in the basis of the T runs and the class map P (56 × 8), read by mode T |
| `inputs/Mprime.in` | Gram matrix of M′ = 29·B₀^#, the basis NN of M′ and the form b, read by modes N and C |
| `inputs/gso-T116.txt`, `inputs/gso-cvp.txt` | the Gram–Schmidt data the runs read (hexadecimal doubles, exact) |
| `inputs/b0.json` | B₀: the form, the generators of S, the class matrices A₁, A₂, the basis changes |
| `tables/reps.json` | the 806 orbit representatives of the class table with their minima |
| `num/num.json` | data of the error lemma (§A.2 of the appendix) |
| `recorded/enum/2026-10-22-sl29-enum.c` | source of the binary of every recorded run. The file name is part of the binary (ELF symbol table), so it is kept |
| `recorded/enum/2026-10-22-sl29-verify-a.py` | the driver of the recorded runs (prepare inputs, merge the T parts, choose the C targets). It reads files of the directory it ran in that are not published; it is here as the record of what ran |
| `recorded/T116/` | `T116-<j>of4.ckpt`, `T116-progress-<j>of4.json`, `T116-<j>-job.log` for the four parts j = 0..3 |
| `recorded/merge/` | `merge.json` (9,293,340 vectors up to sign, 18,513,600 classes, 806 orbits, minimum 98) and `merge-job.log` |
| `recorded/N232/N232.log` | the result line of the N run |
| `recorded/cvp/` | for each lattice `L112.<k>.out` (one line per target: key, radius, hit, nodes, seconds) and `L112.<k>.progress.json`; the same for the control, `control-class0.out` and `control-class0.progress.json`; the summaries `decide-c*.json` of the three jobs A, B, C and their logs `decide-c*-job.log` |
| `recorded/lean-data/` | `export-job.log`, `num-job.log`: the jobs that wrote the lattice files and `num/num.json` |
| `recorded/RECORD.json` | for every file: sha256, the path when the run wrote it, the command, start and end, CPU time, exit status, restarts; the build of the binary |
| `enum-v2/` | `enum.c`, a corrected version of the recorded enumerator, `CHANGES.md` (what changed and what did not), `check-runs.py` (checks the records of a run of enum-v2) and `tests/` (described in `tests/README.md`) |
| `rerun/` | every T, N and C job repeated with enum-v2 on the machine of the recorded runs: `RECORD.json`, `T116/` (`record-<j>.json`, `T116-<j>of4.ckpt`, `T116-progress-<j>of4.json`), `N232/` (`N232.log`, `record.json`), for each lattice and the control (`cvp-c-L112.<k>`, `cvp-c-control`) in `C/` the output `cvp-c-*.out`, its identifier `cvp-c-*.out.id`, the progress file `cvp-c-*.json`, the record `cvp-c-*.record.json` and the log `cvp-c-*.log`, `checks/` (`check-runs-T-N.out`, `check-runs-C.out`, `compare.out`, `compare-record.json`), the positive controls `controls-v2/` and `controls-recorded/` (`out.txt`, `record.json`) and the logs `logs/t116-<j>.log`, `logs/n232.log`, `logs/c.log` |
| `theorem_code_map.md` | each hypothesis of the reduction lemma, the run that supplies it, the check, and what is trusted |
| `assets/enum/enum` | the binary of every recorded run (sha256 `dc9354d3…`) |
| `assets/runs/T116/T116-<j>of4.bin` | the T outputs: one 64-bit record `code << 8 | norm` per vector up to sign (74.3 MB) |
| `assets/runs/cvp/*.tg` | the C targets of each lattice and of the control (15.7 MB) |
| `assets/lattices/L112.XX.lat.json`, `L112.XX.tau.json` | per lattice: the frame, Gram matrix, glue, partner data, targets and their decimal strings, from which `lean/tools/gen_data.py` writes the Lean data (19.3 MB) |

## How to check

```
bash code/verify/fetch.sh                        # the release assets, checked against assets.SHA256SUMS
python3 -I code/verify/v5_wb2_links.py           # about 2 minutes, needs numpy
python3 -m pytest code/tests/test_v5.py          # each linked file, changed, makes its check fail
```

`v5_wb2_links.py` checks, without enumerating: the class table rebuilt from the T outputs and its 806 orbits, with a
word for every class (hT1, hT2); the partner data of every lattice against the table (hT3); that the files the binary
read are the matrices and strings of the Lean data, that the targets of the runs are the targets of the Lean data, and
that each lattice file has the published Gram matrix; that the recorded binary prints the GSO files; the line counts
and hits of every output; the job logs; and integer bounds showing that no intermediate value of the recorded source
overflows. Its docstring lists every check.

The records of the re-run (below) are checked from this directory by

```
python3 -I enum-v2/check-runs.py --runs rerun/T116 --bin assets/runs/T116 --T-input inputs/T116.in \
    --T-gso inputs/gso-T116.txt --N-log rerun/logs/n232.log rerun/N232/N232.log --N-input inputs/Mprime.in
python3 -I enum-v2/check-runs.py --runs rerun/C --tg-dir assets/runs/cvp --C-input inputs/Mprime.in --C-gso inputs/gso-cvp.txt
```

and the tests of enum-v2 against the recorded binary by `python3 -I enum-v2/tests/compare.py assets/enum/enum <enum-v2 binary> <scratch directory>` (about 30 minutes; [enum-v2/tests/README.md](enum-v2/tests/README.md)).

To rebuild the recorded binary: `gcc -O3 -march=native -fno-fast-math -ffp-contract=off -o enum
2026-10-22-sl29-enum.c -lm` with gcc 15.2.0 on the CPU of the recorded runs (Intel Core Ultra 9 288V) gives a file
byte-identical to `assets/enum/enum`, provided the source keeps its file name. On another CPU or compiler the binary
differs. Whether it computes the same thing is the subject of §A.3 of the appendix, not of the hash.

## What the records show

- **T** (four parts, 36.8 CPU hours): every part finished without restart, with the same number of prefixes
  (654,262); the checkpoint, the progress file and the last log line agree.
- **N** (radius 232, 2.0 CPU hours): `hit=-1`. The job has no checkpoint; its record is the one log line.
- **C** (12,426 targets in 12 files, radii 118–134, 11.85 CPU hours with the control): every output line has
  `hit = -1`, and each output has as many lines as its target file. The progress files say `"state": "running"`:
  mode C of the recorded binary never writes a final state. Completion rests on the line counts, on `done` in the
  progress files, on `ncvp` in `decide-c?.json`, and on the job logs, which end each lattice with `ノルム ≤ 8 なし`
  ("no norm ≤ 8"). The first attempt of the job `decide-cA` was stopped by its memory limit after 6 seconds, before
  any C run, and is not used; `recorded/RECORD.json` records it.
- The log lines of the recorded binary are in Japanese: `GSO をファイルから読んだ` means "GSO read from file",
  `接頭辞` "prefixes", `節点` "nodes", `再開` "restarts", `解` "solutions", `浮動小数点だけ通ったもの` "passed in
  floating point only".
- Positive controls run in the recorded jobs: class 0 (a CVP hit of norm 120 at radius 120 on the 496th target),
  class 5 (table lookup 116 + 116) and class 210 (found in the table, b = 116).
- Logs of jobs that stopped before producing any output are not published.
- Some text records here differ from the files the runs wrote: the path prefix of the directory the runs worked in,
  job unit names and old lattice names are removed or replaced by the public names. For each such file
  `recorded/RECORD.json` gives the sha256 of the file as the run wrote it. Data files, outputs and sources are
  unchanged.

## The re-run with enum-v2

`enum-v2/enum.c` corrects the recorded enumerator where §A.3 of the appendix found it fragile (sign halving,
checkpoints, restart of C, parsing of targets, range checks, a completion mark) without changing the search itself;
[enum-v2/CHANGES.md](enum-v2/CHANGES.md) lists every change. Every T, N and C job was repeated with it on the machine of
the recorded runs (53.8 CPU hours, `rerun/`):

- the four T outputs have the sha256 of the recorded ones, with the same node counts;
- N at radius 232 gives `hit=-1` with the same node count;
- on every line of every C output, the control included, key, radius, hit and node count equal the recorded run;
- `enum-v2/check-runs.py` passes on these records, and the tests `enum-v2/tests/compare.py` pass (`rerun/checks/`);
- positive controls that the recorded runs did not have, with both binaries (`rerun/controls-v2/`,
  `rerun/controls-recorded/`): mode N on M″ = M′ + ℤx for a vector x of B₀ of norm 98, which reports a hit at radius
  232 (the search stops at the first hit, here of norm 182) and at radius 98, and none at radius 97; and mode C on two
  cosets x + M′ with no vector of norm ≤ 116 but a vector of norm ≤ 232, as for the case (i) targets, each with a hit
  at radius 232.

Equal outputs test the two binaries against each other on the same machine. They do not show that an enumeration is
complete, and they are not an independent verification.

## Open

- The completeness of the enumeration (that every vector within the radius is visited) is a hand proof (§A.3 of the
  appendix), not formalised and not reviewed by a person.
- The Lean development takes hN, hT1–hT3 and hC as hypotheses. It builds completely ([lean/axioms.txt](../../lean/axioms.txt)
  records the axioms of each main theorem), but a successful build checks the reduction, not the five facts.
- The only other program run on these statements is an enumeration with fplll, with its own
  class coordinates, orbit computation and closest-vector code. It produced the same table and the same verdicts, but
  it shares the inputs, the glue and the reduction (Chapter 5, the section on what each enumeration supplies), so it
  is a cross-check, not a second proof. Its code and records are not in this repository.

## For an independent check

What a new implementation has to produce, and the numbers to compare:

- **Shared inputs.** B₀ with its form, the glue of each lattice (the frame, Φ, Ψ), the class map, the action of S on
  classes, the reduction lemma and the target lists are common to every route through this argument. A check that
  rebuilds them from the published Gram matrices is more independent than one that reads them from here.
- **T.** All vectors y of B₀ with G_T(y) ≤ 116, up to sign: 9,293,340, in 18,513,600 classes mod M′, forming 806
  orbits under S, with minimum 98.
- **N.** No nonzero vector of M′ with norm ≤ 232. The norms on M′ are multiples of 58, so this says that the
  minimum of M′ is at least 290.
- **C.** For each lattice the targets of `assets/runs/cvp/L112.XX.tg` (12,426 in all): no vector of the coset within
  the radius of the target.
- The statement itself, for comparison: each L112.XX has no nonzero vector of norm ≤ 8. A check of it by another
  route does not need any of the above.
