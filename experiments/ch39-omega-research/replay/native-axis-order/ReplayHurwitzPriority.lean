import OmegaChecks.InitPort.StrictReplay

open Lean

def main (args : List String) : IO Unit := do
  let [libs] := args | throw <| IO.userError "supply strict library and local module paths"
  searchPathRef.set (System.SearchPath.parse libs)
  let env ← importModules #[{module := `OmegaHurwitzPriority}] {}
  let roots := #[`Omega.HurwitzPriority.deterministic, `Omega.HurwitzPriority.depth_one, `Omega.HurwitzPriority.depth_two, `Omega.HurwitzPriority.depth_three]
  let count ← OmegaChecks.InitPort.replayStrict env.toKernelEnv roots
  IO.println s!"{roots.size} roots and {count} transitive declarations in fresh kernel, zero axioms"
  for moduleName in env.allImportedModuleNames do
    IO.println moduleName
