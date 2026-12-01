import OmegaChecks.InitPort.StrictReplay

open Lean

def main (args : List String) : IO Unit := do
  let [libs] := args | throw <| IO.userError "supply strict library and local module paths"
  searchPathRef.set (System.SearchPath.parse libs)
  let env ← importModules #[{module := `OmegaUndoWord}] {}
  let roots := #[`Omega.NativeUndoWord.undo_iff, `Omega.NativeUndoWord.reaches_iff]
  let count ← OmegaChecks.InitPort.replayStrict env.toKernelEnv roots
  IO.println s!"{roots.size} roots and {count} transitive declarations in fresh kernel, zero axioms"
  for moduleName in env.allImportedModuleNames do
    IO.println moduleName
