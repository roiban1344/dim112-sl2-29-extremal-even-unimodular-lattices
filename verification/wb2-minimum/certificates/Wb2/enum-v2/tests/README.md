# Tests of enum-v2

| File | What it does | How to run | Time |
|---|---|---|---|
| `compare.py` | The recorded binary against enum-v2: the GSO dump; small lattices against an exact rational enumeration; short runs on the real inputs; restart after `SIGKILL`; rejection of damaged checkpoints and malformed targets. The docstring lists the sections | `python3 -I compare.py <old-binary> <new-binary> <scratch-dir>` | about 30 minutes |
| `parse-check.c` | Reads target files both ways, as the recorded binary and as enum-v2 do, and compares the values bit for bit | `gcc -O2 -o parse-check parse-check.c`, then `./parse-check 56 <file.tg>...` | seconds |
| `pos-controls.py` | Positive controls on the real inputs: mode N on a lattice with a known short vector, and case (i) coset targets at radius 232 | `python3 -I pos-controls.py <binary> <scratch-dir> <seconds per run>` | about 45 minutes |

These compare the binaries with each other and with small cases. They do not show that a production run is complete.
