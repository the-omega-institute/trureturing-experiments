import OmegaChecks.InitPort.StrictReplay

open Lean

def main (args : List String) : IO Unit := do
  let [libs] := args | throw <| IO.userError "supply the local and strict library paths"
  searchPathRef.set (System.SearchPath.parse libs)
  let env ← importModules #[{module := `OmegaHurwitzTransitions}] {}
  let roots := #[`Omega.HurwitzTransitions.next_represents_product, `Omega.HurwitzTransitions.axis_transitions, `Omega.HurwitzTransitions.half_transitions,
    `Omega.HurwitzTransitions.depth_word_counts]
  let count ← OmegaChecks.InitPort.replayStrict env.toKernelEnv roots
  IO.println s!"{roots.size} roots and {count} transitive declarations in fresh kernel, zero axioms"
  for moduleName in env.allImportedModuleNames do
    IO.println moduleName
