import TypeFieldSequenceShell
import TypeASTTableIndexed
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4RawFormulaReader

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKCodec (encodeResult)
open TypedSKValueCodec (bitCode)
open TypeASTTableIndexed (forest table table_exact)
open private type_width field_width context_width from TypeASTTableIndexed
open private subformulas from D5.S0.Rewriting.TypedSKProofSearch
open private field contextFields from D5.S0.Rewriting.TypedSKGoalCodec
open private comp_eval pair_eval left_eval from D5.S0.Rewriting.TypedSKRunCode

/-- The original request is parsed by the shell-based arithmetic and passed
through the same checked first-occurrence table constructor. -/
def reader : Code := .comp table (.pair TypeFieldSequenceShell.reader .left)

theorem reader_formulas (Γ : List Ty) (goal : Ty) :
    reader.eval (TypedSKGoalCodec.encode Γ goal) =
      Part.some (TypeFieldSequence.pack (TypedSKProofSearch.formulas Γ goal)) := by
  rw [reader, comp_eval, pair_eval, TypeFieldSequenceShell.reader_goal, left_eval]
  simp only [Part.bind_some, Part.map_some]
  have enough : (forest (goal :: Γ)).length ≤ (TypedSKGoalCodec.encode Γ goal).unpair.1 := by
    have root := type_width goal
    have rest := context_width Γ
    have frame := field_width (encodeResult (.accepted goal)) (contextFields Γ)
    change (subformulas goal ++ forest Γ).length ≤
      (bitCode (field (encodeResult (.accepted goal)) (contextFields Γ))).unpair.1
    simp only [List.length_append, bitCode, Nat.unpair_pair]
    omega
  exact table_exact _ _ enough

#print axioms reader_formulas

end D5.S0.Rewriting.P4RawFormulaReader
