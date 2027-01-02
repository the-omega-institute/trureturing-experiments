import D5.S0.Rewriting.TypedSKExecutableAcceptance
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4SufficientHypothesis
open TypedSK (Ty Term)
open TypedSKCodec (encodeInput putTokens contextTokens)
open TypedSKProofAcceptance (Evidence)
open TypedSKExecutableAcceptance (accept)

def atom : Ty := .atom 0
def term : Term := .var 0
def width : Nat := (encodeInput [atom] term).length
def budget : Nat := 2 ^ width
def proof : Evidence := ⟨budget, budget, term⟩

theorem widths : width = 14 ∧ (putTokens (contextTokens [atom])).length = 10 := by decide
theorem budget_value : budget = 16384 := by decide

open private successful_observation_stable from D5.S0.Rewriting.TypedSKProofAcceptance

/-- The previous actual L3 word-tape replay uses these two submitted budgets.
Only its success is needed. No least-budget premise enters the new producer. -/
theorem enough_of_original (seen : accept [atom] term atom ⟨11916,11199,term⟩ = .ok ()) :
    accept [atom] term atom proof = .ok () := by
  let c := TypedSKExecutableAcceptance.checkingTarget
  let n := TypedSKExecutableAcceptance.normalizingTarget
  let same := TypedSKProofAcceptance.replay_iff c n [atom] term atom
  obtain ⟨check, evaluation⟩ := (same ⟨11916,11199,term⟩).1 seen
  change TypedSKProofAcceptance.accept c n [atom] term atom proof = .ok ()
  apply (same proof).2
  exact ⟨successful_observation_stable c _ 11916 4468 _ check,
    successful_observation_stable n _ 11199 5185 _ evaluation⟩

#print axioms enough_of_original
end D5.S0.Rewriting.P4SufficientHypothesis
