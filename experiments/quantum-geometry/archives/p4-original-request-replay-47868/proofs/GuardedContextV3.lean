import ReplayRoot

set_option autoImplicit false

namespace Roadmap45.ContextRoute

open D5.S0.Rewriting
open TypedSK (Ty Term)
open P4ProofTermAST (term)
open P4Reindex (result)
open TypedSKCodec (termTokens putTokens)
open TypedSKValueCodec (bitCode)
open Nat.Partrec (Code)
open private reindex from D5.S0.Rewriting.TypedSKProofEvidence
open private emit from PostfixV7
open private Scalar Scalar.code Scalar.value Scalar.correct lit snd comp pair
  dispatch dispatch_value comp_eval pair_eval from D5.S0.Rewriting.TypedSKRunCode

def tagged : Option Term → Nat
  | none => 0
  | some t => Nat.pair 1 (bitCode (putTokens (termTokens t)))

private def serializeIfPresent : Scalar :=
  dispatch snd (lit 0) (pair (lit 1) (comp emit (comp snd snd)))

/-- Keep the validity bit before reading the term field. The encoded AST
for variable zero is zero, and a successful variable still has a live tag. -/
def guardedPayload : Code := .comp (Scalar.code serializeIfPresent) (.pair .zero restore)

private theorem serialize_exact (v : Option Term) :
    Scalar.value serializeIfPresent (Nat.pair 0 (result v)) = tagged v := by
  cases v with
  | none => simp [serializeIfPresent, dispatch_value, snd, result, tagged, lit]
  | some t =>
    have proof := Postfix.frame_exact t
    rw [Postfix.serializer, Scalar.correct, Part.some_inj] at proof
    have nonzero : Nat.pair 1 (term t) ≠ 0 := Nat.ne_of_gt (Nat.left_le_pair _ _)
    simp only [serializeIfPresent, dispatch_value, snd, Nat.unpair_pair, result, nonzero, ite_false,
      pair, lit, comp, tagged]
    rw [proof]

theorem guarded_payload_exact (src dst : List Ty) (t : Term) :
    guardedPayload.eval (source src dst t) = Part.some (tagged (reindex src dst t)) := by
  rw [guardedPayload, comp_eval, pair_eval, show ∀ n : Nat, Code.zero.eval n = Part.some 0
    from fun _ => rfl, shift_result, Part.bind_some, Part.map_some, Part.bind_some, Scalar.correct,
    serialize_exact]

theorem missing_stays_missing (src dst : List Ty) (t : Term)
    (missing : reindex src dst t = none) :
    guardedPayload.eval (source src dst t) = Part.some 0 := by
  rw [guarded_payload_exact, missing, tagged]

#print axioms guarded_payload_exact
#print axioms missing_stays_missing
end Roadmap45.ContextRoute
