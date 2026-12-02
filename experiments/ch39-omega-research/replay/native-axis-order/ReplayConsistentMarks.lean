import OmegaChecks.InitPort.StrictReplay
open Lean

def main (args : List String) : IO Unit := do
  let [libs] := args | throw <| IO.userError "supply the strict and experiment library paths"
  searchPathRef.set (System.SearchPath.parse libs)
  let env ← importModules #[{module := `OmegaConsistentMarks}] {}
  let roots := #[`Omega.MarkedCancellation.selectedSupports, `Omega.MarkedCancellation.completionCount,
                 `Omega.MarkedCancellation.indicatorSelects]
  let count ← OmegaChecks.InitPort.replayStrict env.toKernelEnv roots
  IO.println s!"{roots.size} roots, {count} transitive declarations, zero axioms"
