import CountedOriginalRequest
import OriginalHalt
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option maxRecDepth 8192
set_option maxHeartbeats 100000

namespace D5.S0.Computability.WordNetwork.Q6After500

open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance (observation table)
open private then_word from BatchContinue
open private at_least from StopBudget

theorem fixedRequestFirstTrueHaltFloor :
    ∃ (spent : Nat) (output : Tape),
      34305711676939212176 < spent + 1 ∧
      2^64 < spent + 1 ∧ 31 < output.right.length ∧
      observation output = some requested ∧
      (∀ fuel ≤ spent, run table fuel (S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance.initial request) = none) ∧
      ∀ extra, run table (spent+1+extra) (S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance.initial request) = some (.inr (true,output)) := by
  obtain ⟨_, _, _, _, entered, indexed, indexFloor, indexOverflows, _⟩ :=
    fixedRequestTerminalIndexFloor
  obtain ⟨_, spent, _, output, _, outputWidth, _, _, through, stop, _, decision, early, late⟩ :=
    original_absolute_first
  have untilPrint := then_word entered indexed
  have bound := at_least untilPrint through stop
  exact ⟨spent, output, by omega, by omega, outputWidth, decision, early, late⟩

#print axioms fixedRequestFirstTrueHaltFloor
end D5.S0.Computability.WordNetwork.Q6After500
