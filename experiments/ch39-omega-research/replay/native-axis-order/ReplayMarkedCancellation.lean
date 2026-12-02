import OmegaChecks.InitPort.StrictReplay
open Lean

def main (args : List String) : IO Unit := do
  let [libs] := args | throw <| IO.userError "supply the strict and experiment library paths"
  searchPathRef.set (System.SearchPath.parse libs)
  let env ← importModules #[{module := `OmegaMarkedCancellation}] {}
  let roots := #[`Omega.MarkedCancellation.residualFiberConvex,
                 `Omega.MarkedCancellation.noSurvivorAcrossPresence,
                 `Omega.MarkedCancellation.remainingLabelSymmetry,
                 `Omega.MarkedCancellation.joinFiberAntichains, `Omega.MarkedCancellation.remainingAntichain]
  let count ← OmegaChecks.InitPort.replayStrict env.toKernelEnv roots
  IO.println s!"{roots.size} roots, {count} transitive declarations, zero axioms"
