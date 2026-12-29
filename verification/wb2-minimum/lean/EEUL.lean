/-
Root of the library `EEUL`. `lake build` builds everything below.

- `EEUL.Native.SL29`: `L112_XX_extremal` for XX = 03..14 (the reduction, given the five enumeration facts).
- `EEUL.Native.SL29Num`: `T116_path`, `N232_path`, `L112_XX_cvp_path` (Lemma A.2 on the actual inputs).
- `EEUL.SL29.Reduction`: `no_short`, the reduction in abstract form (no data, no Mathlib).
-/
import EEUL.SL29.Reduction
import EEUL.Native.SL29
import EEUL.Native.SL29Num
