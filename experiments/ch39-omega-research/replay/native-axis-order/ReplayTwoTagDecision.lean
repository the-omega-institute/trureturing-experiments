import OmegaChecks.InitPort.StrictReplay

open Lean

def main (args : List String) : IO Unit := do
  let [libs] := args | throw <| IO.userError "supply the local and strict library paths"
  searchPathRef.set (System.SearchPath.parse libs)
  let env ← importModules #[{module := `OmegaTwoTagDecision}] {}
  let roots := #[`Omega.TwoTagDecision.middleCounts, `Omega.TwoTagDecision.outerCounts,
    `Omega.TwoTagDecision.equalPrior, `Omega.TwoTagDecision.priorGap,
    `Omega.TwoTagDecision.outerEventBound, `Omega.TwoTagDecision.noRationalEvent]
  let count ← OmegaChecks.InitPort.replayStrict env.toKernelEnv roots
  IO.println s!"{roots.size} roots, {count} transitive declarations, zero axioms in a fresh kernel"
  for moduleName in env.allImportedModuleNames do
    IO.println moduleName
