import OmegaChecks.InitPort.StrictReplay

open Lean

def main (args : List String) : IO Unit := do
  let [libs] := args | throw <| IO.userError "supply the proof directory and strict library path"
  searchPathRef.set (System.SearchPath.parse libs)
  let env ← importModules #[{module := `OmegaCentralDepth}] {}
  let roots := #[`Omega.OctantCentralDepth.central_matrix, `Omega.OctantCentralDepth.central_row_sum]
  let count ← OmegaChecks.InitPort.replayStrict env.toKernelEnv roots
  IO.println s!"{roots.size} roots, {count} transitive declarations, zero axioms in a fresh kernel"
