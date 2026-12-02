import OmegaChecks.InitPort.StrictReplay
open Lean

def main (args : List String) : IO Unit := do
  let [libs] := args | throw <| IO.userError "supply the strict and experiment library paths"
  searchPathRef.set (System.SearchPath.parse libs)
  let env ← importModules #[{module := `OmegaMarkAveraging}] {}
  let roots := #[`Omega.MarkedCancellation.sumSelectedWeight, `Omega.MarkedCancellation.lengthLeOfSelectedWeight]
  let count ← OmegaChecks.InitPort.replayStrict env.toKernelEnv roots
  IO.println s!"{roots.size} roots, {count} transitive declarations, zero axioms"
