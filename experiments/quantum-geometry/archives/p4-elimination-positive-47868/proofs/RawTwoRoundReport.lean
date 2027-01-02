import BoundedOrderedFields
import OrderedASTTable
import TwoRoundReport

set_option autoImplicit false

namespace D5.S0.Rewriting.P4RawTwoRoundReport

open Nat.Partrec (Code)
open TypeFieldSequence (pack)
open P4PreparedEliminationRoot (A B C Γ rows raw)
open private comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode

def readTable : Code := .comp P4OrderedASTTable.produce P4BoundedOrderedFields.reader

-- Convert ((table, context), raw) to (table, (context, raw)).
private def arranger : Code :=
  .pair (.comp .left .left) (.pair (.comp .right .left) .right)

def prepare : Code := .comp arranger (.pair readTable Code.id)

/-- The three verified producers are composed into one Code. Its only input
is the original numeric request. -/
def produce : Code := .comp P4TwoRoundReport.produce prepare

theorem original_stack :
    P4BoundedOrderedFields.reader.eval raw = Part.some P4OrderedASTTable.observed := by
  have sameRequest : raw = P4BoundedOrderedFields.raw := rfl
  rw [sameRequest, P4BoundedOrderedFields.original_sample, ← sameRequest]
  rw [← P4PreparedEliminationRoot.raw_request, GoalFrameSequenceFast.reader_goal,
    P4OrderedASTTable.observed_input]
  rfl

theorem original_table :
    readTable.eval raw = Part.some (Nat.pair (pack rows) (pack Γ)) := by
  rw [readTable, comp_eval, original_stack, Part.bind_some,
    P4OrderedASTTable.original_fields_table]

theorem original_packet :
    prepare.eval raw = Part.some (P4TwoRoundReport.input rows Γ raw) := by
  simp only [prepare, arranger, P4TwoRoundReport.input, comp_eval, pair_eval,
    original_table, Code.eval_id, left_eval, right_eval, Nat.unpair_pair,
    Part.bind_some, Part.map_some]

theorem original_report : produce.eval raw = Part.some 59798117134137131615447479306 := by
  rw [produce, comp_eval, original_packet, Part.bind_some, P4TwoRoundReport.numeric_report]

theorem donor_agreement :
    produce.eval raw = P4FirstRule.preparedReader.eval P4PreparedEliminationRoot.selection := by
  rw [produce, comp_eval, original_packet, Part.bind_some, P4TwoRoundReport.donor_agreement]

#print axioms original_stack
#print axioms original_table
#print axioms original_packet
#print axioms original_report
#print axioms donor_agreement
end D5.S0.Rewriting.P4RawTwoRoundReport
