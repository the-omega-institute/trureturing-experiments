import SCopyK2Boundaries

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget)
open D5.S0.Rewriting.TypedSKProofAcceptance (readRun)
open D5.S0.Rewriting.TypedSKRunCode (compile compile_eval)
open D5.S0.Rewriting.TypedSKValueCodec (packInput packRun)
open Roadmap45.R4SCopy (copyWord)
open Roadmap45.R4SCopy.K2Capture (capturedK2)
open Roadmap45.R4SCopy.Request (desiredTypeFrame initialChecker)

theorem read_from_profile
    (profile : ∀ fuel, run checkingTarget.program fuel initialChecker =
      if fuel < 1059362 then none else some (.inr (true, capturedK2)))
    (fuel : Nat) :
    readRun checkingTarget fuel copyWord =
      if fuel < 1059362 then .error .fuel else .ok (true, desiredTypeFrame) := by
  unfold readRun
  rw [initial_unchanged, profile]
  split <;> rfl

theorem compile_from_profile
    (profile : ∀ fuel, run checkingTarget.program fuel initialChecker =
      if fuel < 1059362 then none else some (.inr (true, capturedK2)))
    (fuel : Nat) :
    (compile checkingTarget).eval (packInput (copyWord, fuel)) =
      Part.some (packRun (if fuel < 1059362 then .error .fuel else .ok (true, desiredTypeFrame))) := by
  rw [compile_eval, read_from_profile profile]

#print axioms read_from_profile
#print axioms compile_from_profile

end Roadmap45.R4SCopy.K2Long
