import OmegaChecks.InitPort.StrictReplay

open Lean

def main (args : List String) : IO Unit := do
  let [libs] := args | throw <| IO.userError "supply the local and strict library paths"
  searchPathRef.set (System.SearchPath.parse libs)
  let env ← importModules #[{module := `OmegaActiveGateFlip}] {}
  let roots := #[`Omega.ActiveGateFlip.scalar_from_distance, `Omega.ActiveGateFlip.flip_active_address,
    `Omega.ActiveGateFlip.isolate_offset, `Omega.ActiveGateFlip.isolate_prefix_rate,
    `Omega.ActiveGateFlip.isolate_all_rate, `Omega.ActiveGateFlip.count_first_signs,
    `Omega.ActiveGateFlip.turn_offset_to_prefix_ray]
  let count ← OmegaChecks.InitPort.replayStrict env.toKernelEnv roots
  IO.println s!"{roots.size} roots and {count} transitive declarations in fresh kernel, zero axioms"
  for moduleName in env.allImportedModuleNames do
    IO.println moduleName
