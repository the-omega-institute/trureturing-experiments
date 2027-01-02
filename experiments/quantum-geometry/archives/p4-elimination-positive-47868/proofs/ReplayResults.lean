import FirstReplay
import D5.S0.Rewriting.TypedSKProofEvidence
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4FirstReplay

open Nat.Partrec (Code)
open TypedSK (Ty Term)
open TypedSKCodec (encodeInput encodeResult)
open TypedSKProofAcceptance (Evidence readRun)
open TypedSKExecutableAcceptance (checkingTarget normalizingTarget accept)
open TypedSKValueCodec (bitCode packRun)
open private isFuel from FirstReplay
open private pair_eval from D5.S0.Rewriting.TypedSKRunCode

/-- Both exact source machines run on the same context-and-term bit frame.
The caller gives no fuel. The full normal frame retains the context. -/
def both : Code := .pair (readFirst checkingTarget) (readFirst normalizingTarget)

theorem extract_replay (Γ : List Ty) (a : Ty) (t : Term) (e : Evidence)
    (h : TypedSKProofEvidence.extract Γ a = some (t, e)) :
    both.eval (bitCode (encodeInput Γ t)) =
      Part.some (Nat.pair
        (Nat.pair e.checkingFuel (packRun (.ok (true, encodeResult (.accepted a)))))
        (Nat.pair e.evaluationFuel (packRun (.ok (true, encodeInput Γ e.normal))))) := by
  obtain ⟨replayed, earlyCheck, earlyNormalize⟩ := TypedSKProofEvidence.extract_valid Γ a t e h
  change TypedSKProofAcceptance.accept checkingTarget normalizingTarget Γ t a e = .ok () at replayed
  obtain ⟨checked, normalized⟩ := (TypedSKProofAcceptance.replay_iff checkingTarget normalizingTarget Γ t a e).mp replayed
  have checkDone : isFuel (readRun checkingTarget e.checkingFuel (encodeInput Γ t)) = false := by
    rw [checked]
    rfl
  have normalizeDone : isFuel (readRun normalizingTarget e.evaluationFuel (encodeInput Γ t)) = false := by
    rw [normalized]
    rfl
  have leftResult := original_output checkingTarget (encodeInput Γ t) e.checkingFuel checkDone earlyCheck
  have rightResult := original_output normalizingTarget (encodeInput Γ t) e.evaluationFuel normalizeDone earlyNormalize
  rw [checked] at leftResult
  rw [normalized] at rightResult
  simp only [both, pair_eval, leftResult, rightResult, Part.bind_some, Part.map_some]

#print axioms extract_replay
end D5.S0.Rewriting.P4FirstReplay
