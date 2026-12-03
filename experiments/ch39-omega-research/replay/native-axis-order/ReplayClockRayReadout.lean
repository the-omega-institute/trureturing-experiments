import OmegaChecks.InitPort.StrictReplay

open Lean
def main (args : List String) : IO Unit := do
  let [libs] := args | throw <| IO.userError "expected the strict libraries"
  searchPathRef.set (System.SearchPath.parse libs)
  let env ← importModules #[{module := `OmegaClockRayReadout}] {}
  let roots := #[`Omega.ClockRayReadout.rayDotNonzero, `Omega.ClockRayReadout.axisRayIff,
    `Omega.ClockRayReadout.pairRayIff, `Omega.ClockRayReadout.repeatRayIff,
    `Omega.ClockRayReadout.returnRayIff]
  let count ← OmegaChecks.InitPort.replayStrict env.toKernelEnv roots
  IO.println s!"{roots.size} roots and {count} transitive declarations in fresh kernel, zero axioms"
  for moduleName in env.allImportedModuleNames do
    IO.println moduleName
