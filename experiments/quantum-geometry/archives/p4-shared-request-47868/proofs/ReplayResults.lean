import FirstReplay
import D5.S0.Rewriting.TypedSKProofEvidence

set_option autoImplicit false
namespace D5.S0.Rewriting.P4FirstReplay

open Nat.Partrec (Code)
open TypedSK (Ty Term)
open TypedSKCodec (encodeInput encodeResult)
open TypedSKProofAcceptance (Evidence)
open TypedSKExecutableAcceptance (checkingTarget normalizingTarget)
open TypedSKValueCodec (bitCode packRun)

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
  have leftResult := original_output checkingTarget (encodeInput Γ t) e.checkingFuel
    (by rw [checked]; rfl) earlyCheck
  have rightResult := original_output normalizingTarget (encodeInput Γ t) e.evaluationFuel
    (by rw [normalized]; rfl) earlyNormalize
  rw [checked] at leftResult
  rw [normalized] at rightResult
  simp only [both, Code.eval.eq_5, Seq.seq, Part.map_eq_map, leftResult, rightResult,
    Part.bind_some, Part.map_some]

#print axioms extract_replay
end D5.S0.Rewriting.P4FirstReplay
