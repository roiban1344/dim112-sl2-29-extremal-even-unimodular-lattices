/-
# The common data of the machine-code checkers equals the kernel-checked data of the B0 stage

`EEULFast.SL29.common` (module `EEULFastData.SL29Common`) and `EEUL.SL29.B0` (`B0Data.lean`) were
generated from the same JSON data, but they are separate constants, so their equality is checked
by the kernel with `decide`.
-/
import EEUL.SL29.B0
import EEUL.SL29.ListMat
import EEULFastData.SL29Common

namespace EEUL.SL29

open EEUL.RowCheck Matrix

theorem common_b : EEULFast.SL29.common.b = B0.bL := by decide +kernel
theorem common_g1 : EEULFast.SL29.common.g1 = B0.g1L := by decide +kernel
theorem common_g2 : EEULFast.SL29.common.g2 = B0.g2L := by decide +kernel
theorem common_P0 : EEULFast.SL29.common.P0 = B0.P0L := by decide +kernel
theorem common_A1 : EEULFast.SL29.trL 8 EEULFast.SL29.common.A1 = B0.A1T := by decide +kernel
theorem common_A2 : EEULFast.SL29.trL 8 EEULFast.SL29.common.A2 = B0.A2T := by decide +kernel
theorem common_shA1 : EEULFast.SL29.shp 8 8 EEULFast.SL29.common.A1 = true := by decide +kernel
theorem common_shA2 : EEULFast.SL29.shp 8 8 EEULFast.SL29.common.A2 = true := by decide +kernel

lemma common_A1m : ofRowsR 8 8 EEULFast.SL29.common.A1 = B0.A1m := by
  rw [B0.A1m, ← common_A1, ofRowsR_trL common_shA1, transpose_transpose]

lemma common_A2m : ofRowsR 8 8 EEULFast.SL29.common.A2 = B0.A2m := by
  rw [B0.A2m, ← common_A2, ofRowsR_trL common_shA2, transpose_transpose]

end EEUL.SL29
