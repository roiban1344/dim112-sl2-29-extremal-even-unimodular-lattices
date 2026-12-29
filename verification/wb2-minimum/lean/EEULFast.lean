/-
Root module of the library `EEULFast` (precompileModules). When Lean loads the library it looks for the
initializer of the root module, so a root is needed. It imports the checkers only.
-/
import EEULFast.SL29Check
import EEULFast.SL29Num
