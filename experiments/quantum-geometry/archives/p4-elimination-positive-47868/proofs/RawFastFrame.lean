import RawTwoRoundReport
import FastFromReport

set_option autoImplicit false

namespace D5.S0.Rewriting.P4RawFastFrame

open Nat.Partrec (Code)
open P4PreparedEliminationRoot (A Γ rows raw root marks reportInput)
open TypedSKValueCodec (bitCode)
open TypedSKCodec (encodeInput)
open private comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode

/-- The actual producer, factored at the already verified packet producer.
Both the report and its continuation can use one computed packet. -/
def shared : Code :=
  .comp (.pair Code.id P4TwoRoundReport.produce) P4RawTwoRoundReport.prepare

-- Input is ((table,(context,raw)),report).
private def arrange : Code :=
  .pair (.comp .right (.comp .right .left))
    (.pair (.comp .left .left) (.pair (.comp .left (.comp .right .left)) .right))

def prepare : Code := .comp arrange shared

/-- The original raw is the only input. The ordered AST packet and the
report are computed before passing the original reportInput to FastFromReport. -/
def produce : Code := .comp Roadmap45.FastFromReport.fromReport prepare

theorem producer_factor :
    P4RawTwoRoundReport.produce =
      .comp P4TwoRoundReport.produce P4RawTwoRoundReport.prepare := rfl

private theorem original_shared :
    shared.eval raw = Part.some
      (Nat.pair (P4TwoRoundReport.input rows Γ raw) (Nat.pair (Nat.pair 2 marks) 4)) := by
  have report : P4TwoRoundReport.produce.eval (P4TwoRoundReport.input rows Γ raw) =
      Part.some (Nat.pair (Nat.pair 2 marks) 4) := by
    rw [P4TwoRoundReport.numeric_report]
    exact congrArg Part.some P4PreparedEliminationRoot.fixed_input_data.2.2.symm
  simp only [shared, comp_eval, P4RawTwoRoundReport.original_packet, Part.bind_some,
    pair_eval, Code.eval_id, report, Part.map_some]

theorem report_binding :
    ((Code.comp Code.right shared).eval raw) =
      P4RawTwoRoundReport.produce.eval raw := by
  rw [comp_eval, original_shared, Part.bind_some, right_eval, Nat.unpair_pair,
    P4RawTwoRoundReport.original_report, P4PreparedEliminationRoot.fixed_input_data.2.2]

theorem original_packet :
    prepare.eval raw = Part.some (reportInput raw rows Γ (Nat.pair (Nat.pair 2 marks) 4)) := by
  simp only [prepare, comp_eval, original_shared, Part.bind_some, arrange, pair_eval,
    left_eval, right_eval, P4TwoRoundReport.input, reportInput, Nat.unpair_pair, Part.map_some]

theorem original_frame :
    produce.eval raw = Part.some (bitCode (encodeInput Γ root)) := by
  rw [produce, comp_eval, original_packet, Part.bind_some, Roadmap45.FastFromReport.fixed]

theorem fixed_input_output :
    raw.size = 148 ∧
    (reportInput raw rows Γ (Nat.pair (Nat.pair 2 marks) 4)).size = 1339 ∧
    (encodeInput Γ root).length = 50 ∧
    bitCode (encodeInput Γ root) = 524590384588086760116186038331 := by
  decide +kernel

theorem numeric_frame :
    produce.eval raw = Part.some 524590384588086760116186038331 := by
  rw [original_frame, fixed_input_output.2.2.2]

theorem original_rule_and_frame :
    (Code.comp Code.right shared).eval raw =
      P4FirstRule.preparedReader.eval P4PreparedEliminationRoot.selection ∧
    prepare.eval raw = Part.some (reportInput raw rows Γ (Nat.pair (Nat.pair 2 marks) 4)) ∧
    produce.eval raw = Part.some (bitCode (encodeInput Γ root)) := by
  exact ⟨report_binding.trans P4RawTwoRoundReport.donor_agreement, original_packet, original_frame⟩

#print axioms producer_factor
#print axioms report_binding
#print axioms original_packet
#print axioms original_frame
#print axioms fixed_input_output
#print axioms numeric_frame
#print axioms original_rule_and_frame

end D5.S0.Rewriting.P4RawFastFrame
