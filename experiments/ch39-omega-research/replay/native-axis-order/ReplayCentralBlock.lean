import OmegaChecks.InitPort.StrictReplay

open Lean

def main (args : List String) : IO Unit := do
  let [libs] := args | throw <| IO.userError "supply the proof directory and strict library path"
  searchPathRef.set (System.SearchPath.parse libs)
  let env ← importModules #[{module := `OmegaCentralBlock}] {}
  let roots := #[`Omega.OctantCentralBlock.two_frames, `Omega.OctantCentralBlock.inverse_numerator]
  let count ← OmegaChecks.InitPort.replayStrict env.toKernelEnv roots
  IO.println s!"{roots.size} roots, {count} transitive declarations, zero axioms in a fresh kernel"
