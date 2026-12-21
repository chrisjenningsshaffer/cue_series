import Lake
open Lake DSL

package «apt-mathlib» where
  leanOptions := #[⟨`maxRecDepth, (4000 : Nat)⟩]

require mathlib from git
  "https://github.com/leanprover-community/mathlib4" @ "v4.15.0"

/-- the computational core (no Mathlib), compiled to native code for `native_decide` -/
lean_lib APT where
  precompileModules := true

/-- the Mathlib layer: functions on ℍ, the axioms in Mathlib's language, the proofs -/
@[default_target]
lean_lib APTMathlib
