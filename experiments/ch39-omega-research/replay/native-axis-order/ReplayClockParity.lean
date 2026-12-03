import OmegaChecks.InitPort.StrictReplay

open Lean
def main (args : List String) : IO Unit := do
  let [libs] := args | throw <| IO.userError "expected the strict libraries"
  searchPathRef.set (System.SearchPath.parse libs)
  let env ← importModules #[{module := `OmegaClockParity}] {}
  let roots := #[`Omega.ClockParity.signedUpdate, `Omega.ClockParity.pairedRay,
    `Omega.ClockParity.nextRepeat, `Omega.ClockParity.coarseReturn]
  let count ← OmegaChecks.InitPort.replayStrict env.toKernelEnv roots
  IO.println s!"{roots.size} roots and {count} transitive declarations in fresh kernel, zero axioms"
  for moduleName in env.allImportedModuleNames do
    IO.println moduleName
