import Lake
open Lake DSL

package apt where
  leanOptions := #[⟨`maxRecDepth, (4000 : Nat)⟩]

@[default_target]
lean_lib APT where
  precompileModules := true
  roots := #[`APT]
