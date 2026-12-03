import OmegaChecks.InitPort.StrictReplay

open Lean

def main (args : List String) : IO Unit := do
  let [libs] := args | throw <| IO.userError "supply the local and strict library paths"
  searchPathRef.set (System.SearchPath.parse libs)
  let env ← importModules #[{module := `OmegaWeightedPrimeClock}] {}
  let roots := #[`Omega.WeightedPrimeClock.firstSixSplit,
    `Omega.WeightedPrimeClock.separateAtSeventeen,
    `Omega.WeightedPrimeClock.trialDivisions,
    `Omega.WeightedPrimeClock.residueClasses]
  let count ← OmegaChecks.InitPort.replayStrict env.toKernelEnv roots
  IO.println s!"{roots.size} roots, {count} transitive declarations, zero axioms in a fresh kernel"
