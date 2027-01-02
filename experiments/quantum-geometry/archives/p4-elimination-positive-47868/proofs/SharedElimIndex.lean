import AtomSingleTest
import ShallowRuleJoin

set_option autoImplicit false
namespace D5.S0.Rewriting.P4SharedElimIndex

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKGoalCodec (encode)
open TypedSKProofSearch (formulas)
open TypeFieldSequence (pack)
open P4WorldIndices (numberedRule)
open private ruleNumber from BitmapRoundCode
open private formulas_closed from D5.S0.Rewriting.TypedSKProofSearch
open private deduplicated from WorldIndices
open private formula_bound from FormulaDimensions
open private comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode

-- The ordinal, world, and old bitmap remain the original selector inputs.
-- This builder consumes one actual parsed field list with its raw width.
private def tableArgs : Code :=
  .pair (.pair (.comp TypeASTTableIndexed.table .left) (.comp .left .right))
    (.comp .right .left)

/-- Input is ((parsed fields, raw width),(formula ordinal,(world,old bitmap))). -/
def fromFields : Code :=
  .comp P4ShallowRuleJoin.fromTable (.pair tableArgs (.comp .right .right))

def withReader (reader : Code) : Code :=
  .comp fromFields (.pair (.comp (.pair reader .left) .left) .right)

/-- Raw entrance uses the already checked parser. This is an unbounded
semantic equation. Actual capacity at each stage is measured separately. -/
def code : Code := withReader P4AtomSingleTest.read

private theorem from_original_table (Γ : List Ty) (goal : Ty) :
    let raw := encode Γ goal
    TypeASTTableIndexed.table.eval (Nat.pair (pack (goal :: Γ)) raw.unpair.1) =
      Part.some (pack (formulas Γ goal)) := by
  intro raw
  have exactTable := P4RawFormulaReader.reader_formulas Γ goal
  simpa only [P4RawFormulaReader.reader, raw, comp_eval, pair_eval,
    TypeFieldSequenceShell.reader_goal, left_eval, Part.bind_some, Part.map_some] using exactTable

theorem fields_exact (Γ : List Ty) (goal : Ty) (i w marks : Nat)
    (found : i < (formulas Γ goal).length) (world : w < 2 ^ (formulas Γ goal).length) :
    let raw := encode Γ goal
    fromFields.eval (Nat.pair (Nat.pair (pack (goal :: Γ)) raw.unpair.1)
        (Nat.pair i (Nat.pair w marks))) =
      Part.some (ruleNumber (formulas Γ goal)
        (numberedRule (formulas Γ goal) marks w (formulas Γ goal)[i])) := by
  intro raw
  simp only [fromFields, tableArgs, comp_eval, pair_eval, left_eval, right_eval,
    Nat.unpair_pair, from_original_table, Part.bind_some, Part.map_some, raw]
  exact P4ShallowRuleJoin.table_exact (formulas Γ goal) i _ w marks (formula_bound Γ goal)
    found (deduplicated _) world (fun _ _ h => (formulas_closed Γ goal h).1)

theorem reader_exact (reader : Code) (Γ : List Ty) (goal : Ty) (i w marks : Nat)
    (parsed : reader.eval (encode Γ goal) = Part.some (pack (goal :: Γ)))
    (found : i < (formulas Γ goal).length) (world : w < 2 ^ (formulas Γ goal).length) :
    (withReader reader).eval (Nat.pair (encode Γ goal) (Nat.pair i (Nat.pair w marks))) =
      Part.some (ruleNumber (formulas Γ goal)
        (numberedRule (formulas Γ goal) marks w (formulas Γ goal)[i])) := by
  simpa only [withReader, comp_eval, pair_eval, left_eval, right_eval, Nat.unpair_pair,
    parsed, Part.bind_some, Part.map_some] using fields_exact Γ goal i w marks found world

theorem code_exact (Γ : List Ty) (goal : Ty) (i w marks : Nat)
    (found : i < (formulas Γ goal).length) (world : w < 2 ^ (formulas Γ goal).length) :
    code.eval (Nat.pair (encode Γ goal) (Nat.pair i (Nat.pair w marks))) =
      Part.some (ruleNumber (formulas Γ goal)
        (numberedRule (formulas Γ goal) marks w (formulas Γ goal)[i])) := by
  exact reader_exact _ Γ goal i w marks
    (by rw [P4AtomSingleTest.read_same, GuardedRawIntroduction.read_same, TypeFieldSequenceShell.reader_goal])
    found world

#print axioms fields_exact
#print axioms code_exact

end D5.S0.Rewriting.P4SharedElimIndex
