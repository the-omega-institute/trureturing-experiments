import OmegaChecks.InitPort.StrictReplay

open Lean

def main (args : List String) : IO Unit := do
  let [libs] := args | throw <| IO.userError "supply the strict search path"
  searchPathRef.set (System.SearchPath.parse libs)
  let env ← importModules #[{module := `OmegaAxisRayReadout}] {}
  let names := #["forwardDot", "backwardDot", "forwardReference", "backwardReference"]
  let roots := names.map fun s => Name.str `Omega.AxisRayReadout s
  let count ← OmegaChecks.InitPort.replayStrict env.toKernelEnv roots
  IO.println s!"{roots.size} roots and {count} transitive declarations in fresh kernel, zero axioms"
  for moduleName in env.allImportedModuleNames do
    IO.println moduleName
