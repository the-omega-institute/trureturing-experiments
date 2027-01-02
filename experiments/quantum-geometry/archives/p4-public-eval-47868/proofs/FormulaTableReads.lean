import EvalLaws
import TypeASTTableIndexed
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace D5.S0.Rewriting.P4FormulaTableReads
open Nat.Partrec (Code)
open TypedSK (Ty)
open TypeFieldSequence (pack)
open TypeFieldAST (ast)
open private cons from TypeFieldSequence
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit inc fst snd
  comp pair choose repeatStep from D5.S0.Rewriting.TypedSKRunCode

private def dropOne : Scalar := comp snd snd
private def headTag : Scalar := choose fst (lit 0) (pair (lit 1) (comp fst snd))
private def pickScalar : Scalar := comp headTag (repeatStep dropOne)

private theorem dropOne_exact (rows : List Ty) :
    Scalar.value dropOne (pack rows) = pack rows.tail := by
  cases rows <;> simp [dropOne, comp, snd, pack, cons]

private theorem dropped (n : Nat) (rows : List Ty) :
    ((Scalar.value dropOne)^[n]) (pack rows) = pack (rows.drop n) := by
  induction n generalizing rows with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply, dropOne_exact, ih]
    cases rows <;> simp

private def got : Option Ty → Nat
  | none => 0
  | some value => Nat.pair 1 (ast value)

private theorem tag_exact (rows : List Ty) :
    Scalar.value headTag (pack rows) = got rows.head? := by
  cases rows <;> simp [headTag, choose, comp, fst, snd, pack, cons, lit, pair, got]

/-- Random access in the actual ordered table. A positive tag distinguishes
a present `atom 0` from an out-of-range row. -/
def pick : Code := Scalar.code pickScalar

theorem pick_at (rows : List Ty) (index : Nat) :
    pick.eval (Nat.pair (pack rows) index) = Part.some (got rows[index]?) := by
  rw [pick, Scalar.correct]
  simp only [pickScalar, comp, repeatStep, Nat.unpair_pair, dropped, tag_exact]
  exact congrArg Part.some (congrArg got (show (rows.drop index).head? = rows[index]? from by induction index generalizing rows with
    | zero => cases rows <;> simp
    | succ n ih => cases rows with
      | nil => rfl
      | cons a rest => exact ih rest))

private def readSourceScalar (Γ : List Ty) (goal : Ty) := (D5.S0.Rewriting.TypedSKGoalCodec.encode Γ goal)

def readSource : Code := .comp pick (.pair (.comp TypeASTTableIndexed.reader .left) .right)

theorem reads_original (Γ : List Ty) (goal : Ty) (index : Nat) :
    readSource.eval (Nat.pair (readSourceScalar Γ goal) index) =
      Part.some (got (TypedSKProofSearch.formulas Γ goal)[index]?) := by
  simp only [readSource, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair,
    Part.bind_some, Part.map_some, readSourceScalar, TypeASTTableIndexed.reader_formulas, pick_at]

#print axioms pick_at
#print axioms reads_original
end D5.S0.Rewriting.P4FormulaTableReads
