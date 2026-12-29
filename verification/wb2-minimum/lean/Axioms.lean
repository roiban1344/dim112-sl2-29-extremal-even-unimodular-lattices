/-
Prints the type and the axioms of each main theorem. Run after `lake build`:
    lake env lean Axioms.lean > axioms.txt
Allowed axioms: `propext`, `Classical.choice`, `Quot.sound` (standard), and for each check run by `native_decide`
the axiom `<check>._native.native_decide.ax_1_1` that states its computed result (trusts the Lean compiler and runtime). Hypotheses of a theorem are not axioms and are not listed here.
-/
import EEUL

set_option pp.proofs false

-- the definition in the conclusion of the main theorems
#print EEUL.IsExtremal
#print EEUL.IsEvenUnimodular
#print EEUL.IsLattice
#print EEUL.IsEven
#print EEUL.IsUnimodular
#print EEUL.IsMinNorm
#print EEUL.extremalMin

-- kernel only (no native_decide)
#check @EEUL.SL29.no_short
#print axioms EEUL.SL29.no_short
#check @EEUL.SL29.side_core
#print axioms EEUL.SL29.side_core
#check @EEUL.SL29.lat_extremal
#print axioms EEUL.SL29.lat_extremal
#check @EEUL.SL29.lemmaC
#print axioms EEUL.SL29.lemmaC
#check @EEUL.SL29.T_path
#print axioms EEUL.SL29.T_path
#check @EEUL.SL29.N_path
#print axioms EEUL.SL29.N_path
#check @EEUL.SL29.C_path
#print axioms EEUL.SL29.C_path

-- the twelve lattices (native_decide checks + kernel reduction)
#check @EEUL.SL29.L112_03_extremal
#print axioms EEUL.SL29.L112_03_extremal
#check @EEUL.SL29.L112_04_extremal
#print axioms EEUL.SL29.L112_04_extremal
#check @EEUL.SL29.L112_05_extremal
#print axioms EEUL.SL29.L112_05_extremal
#check @EEUL.SL29.L112_06_extremal
#print axioms EEUL.SL29.L112_06_extremal
#check @EEUL.SL29.L112_07_extremal
#print axioms EEUL.SL29.L112_07_extremal
#check @EEUL.SL29.L112_08_extremal
#print axioms EEUL.SL29.L112_08_extremal
#check @EEUL.SL29.L112_09_extremal
#print axioms EEUL.SL29.L112_09_extremal
#check @EEUL.SL29.L112_10_extremal
#print axioms EEUL.SL29.L112_10_extremal
#check @EEUL.SL29.L112_11_extremal
#print axioms EEUL.SL29.L112_11_extremal
#check @EEUL.SL29.L112_12_extremal
#print axioms EEUL.SL29.L112_12_extremal
#check @EEUL.SL29.L112_13_extremal
#print axioms EEUL.SL29.L112_13_extremal
#check @EEUL.SL29.L112_14_extremal
#print axioms EEUL.SL29.L112_14_extremal

-- Lemma A.2 on the actual inputs
#check @EEUL.SL29.T116_path
#print axioms EEUL.SL29.T116_path
#check @EEUL.SL29.N232_path
#print axioms EEUL.SL29.N232_path
#check @EEUL.SL29.L112_03_cvp_path
#print axioms EEUL.SL29.L112_03_cvp_path
#check @EEUL.SL29.L112_04_cvp_path
#print axioms EEUL.SL29.L112_04_cvp_path
#check @EEUL.SL29.L112_05_cvp_path
#print axioms EEUL.SL29.L112_05_cvp_path
#check @EEUL.SL29.L112_06_cvp_path
#print axioms EEUL.SL29.L112_06_cvp_path
#check @EEUL.SL29.L112_07_cvp_path
#print axioms EEUL.SL29.L112_07_cvp_path
#check @EEUL.SL29.L112_08_cvp_path
#print axioms EEUL.SL29.L112_08_cvp_path
#check @EEUL.SL29.L112_09_cvp_path
#print axioms EEUL.SL29.L112_09_cvp_path
#check @EEUL.SL29.L112_10_cvp_path
#print axioms EEUL.SL29.L112_10_cvp_path
#check @EEUL.SL29.L112_11_cvp_path
#print axioms EEUL.SL29.L112_11_cvp_path
#check @EEUL.SL29.L112_12_cvp_path
#print axioms EEUL.SL29.L112_12_cvp_path
#check @EEUL.SL29.L112_13_cvp_path
#print axioms EEUL.SL29.L112_13_cvp_path
#check @EEUL.SL29.L112_14_cvp_path
#print axioms EEUL.SL29.L112_14_cvp_path
