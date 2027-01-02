import FixedPositive
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow

open Nat.Partrec (Code)
open D5.S0.Rewriting
open P4PreparedEliminationRoot (A Γ root raw rows)
open GuardBounds (cap subject physical reportArg originalReportRest replayReceipt)
open private comp_eval pair_eval left_eval right_eval Scalar.correct from D5.S0.Rewriting.TypedSKRunCode
open private constant_value from SharedROM
open private width from Prefix

def witness : TypedSKProofAcceptance.Evidence := ⟨133425,103493,root⟩

def resultWire := TypedSKProofWire.encode Γ A root witness

theorem wire_number : resultWire =
  101784873768827724566103926846891649754533044220884407358046577943169829336193873259426761569792830256902444464919827513782485987914384828075109844474534768259876477 := by
  decide +kernel

theorem actual_assembly : (GuardedWire.run 6).eval physical = Part.some resultWire := by
  have fields : ∀ t ∈ A :: Γ, (TypedSKCodec.encodeResult (.accepted t)).length ≤ 20 := by
    intro t ht
    simp only [Γ, List.mem_cons, List.not_mem_nil, or_false] at ht
    rcases ht with rfl | rfl | rfl <;> decide +kernel
  have limited : (TypedSKGoalCodec.encode Γ A).unpair.1 ≤ 80 := by decide +kernel
  have same : physical =
      P4PositiveEndpoint.packet (TypedSKGoalCodec.encode Γ A)
        (TypedSKCodec.putTokens (TypedSKCodec.contextTokens Γ)).length subject replayReceipt := by
    decide +kernel
  rw [same, GuardedWire.equal_original 6 Γ A _ _ _ limited fields, Scalar.correct]
  have inputEq : subject = TypedSKValueCodec.bitCode (TypedSKCodec.encodeInput Γ root) := rfl
  have replayEq : replayReceipt = Nat.pair
      (Nat.pair witness.checkingFuel (TypedSKValueCodec.packRun (.ok (true, TypedSKCodec.encodeResult (.accepted A)))))
      (Nat.pair witness.evaluationFuel (TypedSKValueCodec.packRun (.ok (true, TypedSKCodec.encodeInput Γ witness.normal)))) := by
    decide +kernel
  have sizeEq : (TypedSKCodec.putTokens (TypedSKCodec.contextTokens Γ)).length =
      width Γ := rfl
  rw [replayEq, inputEq, sizeEq]
  unfold resultWire
  rw [← P4PositiveEndpoint.assembled Γ A root witness]

theorem actual_report : originalReportRest.eval raw = Part.some reportArg.unpair.2 := by
  rw [originalReportRest, comp_eval, P4RawTwoRoundReport.original_packet, Part.bind_some, pair_eval,
    pair_eval, P4TwoRoundReport.numeric_report]
  simp only [P4TwoRoundReport.input, comp_eval, left_eval, right_eval, Nat.unpair_pair,
    Part.bind_some, Part.map_some]
  congr 1
  decide +kernel

theorem actual_frame : (GuardBounds.fromRawFrame originalReportRest).eval raw = Part.some subject := by
  have same : Nat.pair raw reportArg.unpair.2 = reportArg := by decide +kernel
  rw [GuardBounds.fromRawFrame, comp_eval, pair_eval, Code.eval_id, actual_report,
    Part.bind_some, Part.map_some, Part.bind_some, same]
  exact FastFromReport.fixed

theorem actual_positive (replay : bothReceipts.eval subject = Part.some replayReceipt) :
    positive.eval raw = Part.some resultWire := by
  simp only [positive, GuardBounds.full, GuardBounds.prepare, comp_eval, pair_eval, Code.eval_id,
    ContextWidthRepair.fixed_width, actual_frame, replay, Part.bind_some, Part.map_some]
  exact actual_assembly

theorem bounded_answer (wire : Nat) (got : (GuardedWire.run 6).evaln cap physical = some wire) :
    wire = resultWire := by
  have output : wire ∈ (GuardedWire.run 6).eval physical := Code.evaln_sound got
  rw [actual_assembly] at output
  exact Part.mem_some_iff.mp output

#print axioms wire_number
#print axioms actual_assembly
#print axioms actual_report
#print axioms actual_positive
#print axioms bounded_answer

end Roadmap45.IndexedWindow
