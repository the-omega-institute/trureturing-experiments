import OmegaChecks.InitPort.StrictReplay

open Lean

def main (args : List String) : IO Unit := do
  let [libs] := args | throw <| IO.userError "supply strict library and local module paths"
  searchPathRef.set (System.SearchPath.parse libs)
  let env ← importModules #[{module := `OmegaLabelledGuard}] {}
  let roots := #[`Omega.LabelledGuard.reverseRelative, `Omega.LabelledGuard.enabled_iff_score_zero, `Omega.LabelledGuard.slopeHalfMenu, `Omega.LabelledGuard.slopeThirdMenu, `Omega.LabelledGuard.slopeTwoThirdsMenu, `Omega.LabelledGuard.slopeFifthMenu]
  let count ← OmegaChecks.InitPort.replayStrict env.toKernelEnv roots
  IO.println s!"{roots.size} roots and {count} transitive declarations in fresh kernel, zero axioms"
  for moduleName in env.allImportedModuleNames do
    IO.println moduleName
