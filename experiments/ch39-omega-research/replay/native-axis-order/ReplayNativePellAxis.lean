import OmegaChecks.InitPort.StrictReplay

open Lean

def main (args : List String) : IO Unit := do
  let [libs] := args | throw <| IO.userError "supply strict and local library paths"
  searchPathRef.set (System.SearchPath.parse libs)
  let env ← importModules #[{module := `OmegaNativePellAxis}] {}
  let roots := #[`Omega.NativePellAxis.orbitNorm, `Omega.NativePellAxis.spinGram,
    `Omega.NativePellAxis.sumOfSquares]
  let count ← OmegaChecks.InitPort.replayStrict env.toKernelEnv roots
  IO.println s!"{roots.size} roots and {count} transitive declarations in fresh kernel, zero axioms"
