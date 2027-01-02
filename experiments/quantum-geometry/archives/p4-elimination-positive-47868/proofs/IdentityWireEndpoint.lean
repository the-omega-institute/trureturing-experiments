import IdentityFrameSmall
import CompactWire
import Identity

set_option autoImplicit false
namespace D5.S0.Rewriting.IdentityWireEndpoint

open Nat.Partrec (Code)
open TypedSK (Ty identity)
open TypedSKCodec (encodeInput)
open TypedSKValueCodec (bitCode)
open TypedSKGoalCodec (encode)
open TypedSKProofAcceptance (Evidence)
open TypedSKProofEvidence (extract)
open private comp_eval pair_eval from D5.S0.Rewriting.TypedSKRunCode

def inputFrame : Code := .pair Code.id IdentityRawFrame.smallRawFrame

theorem input_exact (n : Nat) :
    inputFrame.eval (encode [] (.arr (.atom n) (.atom n))) =
      Part.some (Nat.pair (encode [] (.arr (.atom n) (.atom n)))
        (bitCode (encodeInput [] (identity (.atom n))))) := by
  rw [inputFrame, pair_eval, Code.eval_id, IdentityRawFrame.same_eval,
    IdentityRawFrame.raw_frame]
  simp only [ite_true, Part.bind_some, Part.map_some]

def code : Code := .comp P4CompactReplay.compactPositive inputFrame

theorem wire_exact (n : Nat) (e : Evidence)
    (found : extract [] (.arr (.atom n) (.atom n)) = some (identity (.atom n),e)) :
    code.eval (encode [] (.arr (.atom n) (.atom n))) =
      Part.some (TypedSKProofWire.encode [] (.arr (.atom n) (.atom n)) (identity (.atom n)) e) := by
  rw [code, comp_eval, input_exact, Part.bind_some]
  exact P4CompactReplay.positive_exact _ _ _ _ found

theorem fixed_original :
    ∃ e, extract [] P4Positive.claim = some (P4Positive.term,e) ∧
      code.eval (encode [] P4Positive.claim) =
        Part.some (TypedSKProofWire.encode [] P4Positive.claim P4Positive.term e) ∧
      TypedSKExecutableAcceptance.accept [] P4Positive.term P4Positive.claim e = .ok () := by
  obtain ⟨e,found,accepted⟩ := P4Positive.identity_extract_exists
  exact ⟨e,found,wire_exact 0 e found,accepted⟩

#print axioms fixed_original
end D5.S0.Rewriting.IdentityWireEndpoint
