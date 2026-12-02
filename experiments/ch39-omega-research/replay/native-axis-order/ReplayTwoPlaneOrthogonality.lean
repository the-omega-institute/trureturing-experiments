import OmegaChecks.InitPort.StrictReplay

open Lean

def main (args : List String) : IO Unit := do
  let [libs] := args | throw <| IO.userError "supply strict and local library paths"
  searchPathRef.set (System.SearchPath.parse libs)
  let env ← importModules #[{module := `OmegaTwoPlaneOrthogonality}] {}
  let roots := #[`Omega.TwoPlaneOrthogonality.cayleyBlockEnergy, `Omega.TwoPlaneOrthogonality.fourSignedProbes,
    `Omega.TwoPlaneOrthogonality.weightedCayleyFloor]
  let count ← OmegaChecks.InitPort.replayStrict env.toKernelEnv roots
  IO.println s!"{roots.size} roots and {count} transitive declarations in fresh kernel, zero axioms"
