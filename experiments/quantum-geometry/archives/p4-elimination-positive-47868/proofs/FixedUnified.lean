import UnifiedDispatch
import IdentityWireEndpoint
import StreamRequest

set_option autoImplicit false
namespace D5.S0.Rewriting.P4FixedUnified
open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKProofSearch (search)
open TypedSKGoalCodec (encode)
open TypedSKCountermodel (Model)
open P4UnifiedDispatch (route)

def code : Code := route IdentityWireEndpoint.code P4StreamingBody.wire

theorem ordinary_malformed (raw : Nat) (bad : TypedSKGoalCodec.decode raw = none) :
    code.eval raw = Part.some 0 :=
  P4UnifiedDispatch.malformed _ _ raw bad

/-- The kept identity producer computes the frame and replay from this raw.
This statement concerns the semantic evaluator. -/
theorem identity_wire :
    ∃ e, TypedSKProofEvidence.extract [] P4Positive.claim = some (P4Positive.term,e) ∧
      code.eval (encode [] P4Positive.claim) =
        Part.some (TypedSKProofWire.encode [] P4Positive.claim P4Positive.term e) ∧
      TypedSKExecutableAcceptance.accept [] P4Positive.term P4Positive.claim e = .ok () := by
  obtain ⟨e,found,wire,accepted⟩ := IdentityWireEndpoint.fixed_original
  have yes : search [] P4Positive.claim = true := by decide +kernel
  exact ⟨e,found,by simpa [code, P4UnifiedDispatch.on_request, yes] using wire,accepted⟩

open private body from D5.S0.Rewriting.TypedSKNegativeProofWire

theorem bounded_body_wire (Γ : List Ty) (goal : Ty) (m : Model)
    (found : TypedSKCountermodel.extract Γ goal = some m)
    (failed : search Γ goal = false)
    (fits : P4StreamBridge.BodyFits m) (width : (body m).length ≤ 32)
    (check : TypedSKCountermodel.check Γ goal m = .ok ()) :
    let output := TypedSKNegativeProofWire.encodeNegative Γ goal m
    code.eval (encode Γ goal) = Part.some output ∧
      TypedSKNegativeProofWire.verifyNegative Γ goal output = some (.ok ()) := by
  exact P4UnifiedDispatch.negative_wire _ _ Γ goal m failed
    (P4StreamRequest.exact_wire Γ goal m found fits width) check

#print axioms identity_wire
#print axioms bounded_body_wire
end D5.S0.Rewriting.P4FixedUnified
