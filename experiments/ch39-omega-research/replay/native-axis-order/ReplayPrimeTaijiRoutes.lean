import OmegaChecks.InitPort.StrictReplay

open Lean

def main (args : List String) : IO Unit := do
  let [libs] := args | throw <| IO.userError "supply the local and strict library paths"
  searchPathRef.set (System.SearchPath.parse libs)
  let env ← importModules #[{module := `OmegaPrimeTaijiRoutes}] {}
  let roots := #[`Omega.PrimeTaijiRoutes.originalCollision, `Omega.PrimeTaijiRoutes.extendedCollision,
    `Omega.PrimeTaijiRoutes.originalWindow, `Omega.PrimeTaijiRoutes.extendedWindow, `Omega.PrimeTaijiRoutes.moduli]
  let count ← OmegaChecks.InitPort.replayStrict env.toKernelEnv roots
  IO.println s!"{roots.size} roots, {count} transitive declarations, zero axioms in a fresh kernel"
