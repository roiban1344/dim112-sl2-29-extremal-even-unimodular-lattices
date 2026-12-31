# L112.01: the minimum, the automorphism group and the type $W_a^2$

This directory holds the computations for the proof that L112.01 has minimum 10, for its automorphism group, and for the
genus of type $W_a^2$, which contains L112.01 and L112.02. [`code/README.md`](code/README.md) describes the programs.

| path | contents |
|---|---|
| `construction/` | L112.01 = L_τ = {(x, xτ + 2y)/√2 : x, y ∈ L₅₆}: the Gram matrix of L₅₆, τ, two generators of SL₂(29) on L₅₆, and the basis change to `lattices/L112.01/gram.txt` |
| `check_construction.py` | an exact check of `construction/` (standard library only, seconds) |
| `certificates/` | orbit representatives, coset certificates, the classes of the genus ([`README.md`](certificates/README.md)) |
| `code/` | the programs |
| `even-bounding-fast/` | the check of the even cosets with a fused integer kernel, and its run |

    python3 -m pip install -r requirements-verify.txt   # NumPy; a C compiler is needed too
    python3 code/verify/v0_inputs.py                    # inputs only, about 20 seconds
    bash code/verify/proof.sh                           # the proof, about 1.2 CPU hours

The deduction of the minimum from the computed facts is checked in Lean in [`../../lean-audit/`](../../lean-audit/).
