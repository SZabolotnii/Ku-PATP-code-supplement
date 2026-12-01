import Lake
open Lake DSL

package PATP where
  srcDir := "Lean"

require mathlib from git
  "https://github.com/leanprover-community/mathlib4" @ "v4.26.0"

@[default_target]
lean_lib PATP where
  roots := #[`PATP]
