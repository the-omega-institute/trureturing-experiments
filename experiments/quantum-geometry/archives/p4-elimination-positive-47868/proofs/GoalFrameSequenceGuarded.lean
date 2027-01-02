import GoalFrameSequenceFast
import GoalFieldGuarded

set_option autoImplicit false
namespace D5.S0.Rewriting.GoalFrameSequenceGuarded

open Nat.Partrec (Code)
open private Scalar Scalar.mk Scalar.value Scalar.code Scalar.correct
  arg lit fst snd comp pair repeatStep dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private comp_value from CheckedCompact
open private pair_value from AbstractWalk
open private readOne remaining stack consumeResult nonempty step finish scan from GoalFrameSequenceFast

private def readBalanced : Scalar :=
  Scalar.mk GoalFieldGuarded.reader (Scalar.value readOne)
    (fun n => (GoalFieldGuarded.reader_same n).trans ((GoalFieldBalanced.reader_same n).trans (Scalar.correct readOne n)))

private def advanceField : Scalar :=
  comp consumeResult (pair (comp readBalanced remaining) stack)

private def advanceFrame : Scalar := dispatch fst (lit 0) (dispatch remaining arg advanceField)

private def scanBalanced : Scalar :=
  comp finish (comp (repeatStep advanceFrame) (pair (pair (lit 1) (pair arg (lit 0))) fst))

def reader : Code := Scalar.code scanBalanced

private theorem step_same : Scalar.value advanceFrame = Scalar.value step := by
  funext n
  simp [advanceFrame, advanceField, step, nonempty, dispatch_value, readBalanced, comp_value, pair_value]

theorem reader_same (n : Nat) : reader.eval n = GoalFrameSequenceFast.reader.eval n := by
  rw [reader, GoalFrameSequenceFast.reader, Scalar.correct, Scalar.correct]
  simp only [scanBalanced, scan, comp_value, repeatStep, step_same]

#print axioms reader_same
end D5.S0.Rewriting.GoalFrameSequenceGuarded
