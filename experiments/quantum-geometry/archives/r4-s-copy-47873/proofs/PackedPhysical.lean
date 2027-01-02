import PackedFuel
import CheckpointChain
import SourceEndStates

set_option autoImplicit false

namespace Roadmap45.PackedReplay
open D5.S0.Computability
open D5.S0.Rewriting.TypedSKCodec (Bits)
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget normalizingTarget)
open Roadmap45.IdentityCertificate (checker normalizer checkStart evalStart)

theorem source_profile (m : Complexity.Machine) (start : Complexity.Config m) (n : Nat)
    (out : Bool × Complexity.Tape)
    (pre : Complexity.run m n start = none)
    (terminal : Complexity.run m (n+1) start = some out) (fuel : Nat) :
    Complexity.run m fuel start = if fuel < n+1 then none else some out := by
  split
  · next early =>
    cases currently : Complexity.run m fuel start with
    | none => rfl
    | some seen =>
      have never := Complexity.run_mono m (show fuel ≤ n by omega) start seen currently
      rw [pre] at never
      cases never
  · next enough =>
    exact Complexity.run_mono m (Nat.le_of_not_gt enough) start out terminal

theorem check_physical (fuel : Nat) (w : Bits) :
    WordNetwork.run checkingTarget.program fuel (checkingTarget.initial w) =
      (Complexity.run checker fuel (checkStart w)).map
        (fun (d,t) => Sum.inr (d, WordNetwork.encodeTape t)) := by
  have fit : checker.states+1 ≤ 4096 := by decide
  change WordNetwork.run (WordNetwork.compile checker fit) fuel
    (WordNetwork.initial (WordNetwork.compile checker fit) w) = _
  rw [WordNetwork.initial_encode, WordNetwork.run_encode]
  rfl

theorem norm_physical (fuel : Nat) (w : Bits) :
    WordNetwork.run normalizingTarget.program fuel (normalizingTarget.initial w) =
      (Complexity.run normalizer fuel (evalStart w)).map
        (fun (d,t) => Sum.inr (d, WordNetwork.encodeTape t)) := by
  have fit : normalizer.states+1 ≤ 4096 := by decide
  change WordNetwork.run (WordNetwork.compile normalizer fit) fuel
    (WordNetwork.encodeConfig normalizer fit (evalStart w)) = _
  rw [WordNetwork.run_encode]

#print axioms source_profile
#print axioms check_physical
#print axioms norm_physical
end Roadmap45.PackedReplay
