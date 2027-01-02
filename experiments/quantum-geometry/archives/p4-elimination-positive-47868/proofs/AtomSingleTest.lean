import SharedAtomRoute

set_option autoImplicit false
namespace D5.S0.Rewriting.P4AtomSingleTest

open Nat.Partrec (Code)
open private Scalar Scalar.mk Scalar.code Scalar.value Scalar.correct
  arg lit inc fst snd comp pair positive choose below dispatch dispatch_value repeatStep
  comp_eval pair_eval from D5.S0.Rewriting.TypedSKRunCode
open private select select_negative select_positive once from UnifiedDispatch
open private compactValidation skipSettled parseCompact from GoalFieldGuarded
open private new_beginState new_finish new_width new_numeral new_terminate new_proceed new_settled
  from GoalFieldBalanced
open private remaining stack consumeResult finish from GoalFrameSequenceFast
open private advanceField advanceFrame scanBalanced readBalanced from GoalFrameSequenceGuarded
open private shape from SharedAtomShape
open private emit tagFlag from SharedAtomWire

/-- Evaluate the predicate once and branch on the resulting small value. -/
private def branch (test onZero onPositive : Scalar) : Scalar :=
  Scalar.mk (.comp (select (Scalar.code onPositive) (Scalar.code onZero))
    (.pair .id (.comp (Scalar.code positive) (Scalar.code test))))
    (fun n => if Scalar.value test n = 0 then Scalar.value onZero n else Scalar.value onPositive n) (fun n => by
    simp only [comp_eval, pair_eval, Code.eval_id, Scalar.correct test n, Part.bind_some,
      Scalar.correct positive _, Part.map_some]
    change (select (Scalar.code onPositive) (Scalar.code onZero)).eval (Nat.pair n
      (if Scalar.value test n = 0 then 0 else 1)) = _
    by_cases h : Scalar.value test n = 0
    · simp only [h, ite_true, select_negative, Scalar.correct onZero n]
    · simp only [h, ite_false, select_positive, Scalar.correct onPositive n])

private def fieldStep : Scalar :=
  branch fst
    (branch new_width (lit (new_settled 0))
      (branch (comp snd (comp P4FastGoalHalving.halve new_numeral)) new_terminate
        (below (lit 1) new_width new_proceed (lit (new_settled 0)))))
    arg

private theorem field_step_same : Scalar.value fieldStep = Scalar.value skipSettled := by
  funext n
  simp only [fieldStep, skipSettled, branch, dispatch_value]

private def fieldParse : Scalar :=
  comp new_finish (comp (repeatStep fieldStep) (pair new_beginState (comp inc fst)))

private def fieldRead : Code := Scalar.code (branch compactValidation fieldParse (lit 0))

private theorem field_same (n : Nat) : fieldRead.eval n = GoalFieldGuarded.reader.eval n := by
  rw [fieldRead, GoalFieldGuarded.reader, Scalar.correct, Scalar.correct]
  simp only [branch, dispatch_value,
    fieldParse, parseCompact, comp, repeatStep, field_step_same]

private def readField : Scalar :=
  Scalar.mk fieldRead (Scalar.value readBalanced) (fun n => by
    rw [field_same]
    exact Scalar.correct readBalanced n)

private def frameStep : Scalar :=
  branch fst (lit 0) (branch remaining arg (comp consumeResult (pair (comp readField remaining) stack)))

private theorem frame_step_same : Scalar.value frameStep = Scalar.value advanceFrame := by
  funext n
  simp only [frameStep, advanceFrame, advanceField, branch, dispatch_value, comp, pair, readField]

private def frameRead : Code :=
  Scalar.code (comp finish (comp (repeatStep frameStep) (pair (pair (lit 1) (pair arg (lit 0))) fst)))

private theorem frame_same (n : Nat) : frameRead.eval n = GoalFrameSequenceGuarded.reader.eval n := by
  rw [frameRead, GoalFrameSequenceGuarded.reader, Scalar.correct, Scalar.correct]
  simp only [scanBalanced,
    comp, repeatStep, frame_step_same]

def read : Code := .comp TypeFieldSequenceShell.fields (.pair frameRead .left)

theorem read_same (raw : Nat) : read.eval raw = GuardedRawIntroduction.read.eval raw := by
  rw [read, GuardedRawIntroduction.read, comp_eval, comp_eval, pair_eval, pair_eval, frame_same]

def packet : Code :=
  .comp (.pair .left (Scalar.code (comp shape snd))) (.pair .id read)

theorem packet_same (raw : Nat) : packet.eval raw = P4SharedAtom.packet.eval raw := by
  rw [packet, P4SharedAtom.packet, comp_eval, comp_eval, pair_eval, pair_eval, read_same]

def code : Code := .comp (.comp (once emit) (.pair .id tagFlag)) packet

theorem code_same (raw : Nat) : code.eval raw = P4SharedAtom.code.eval raw := by
  rw [code, P4SharedAtom.code, comp_eval, comp_eval, packet_same]

def withFallback (fallback : Code) : Code :=
  .comp (.comp (select emit (.comp fallback .left)) (.pair .id tagFlag)) packet

theorem with_fallback_same (fallback : Code) (raw : Nat) :
    (withFallback fallback).eval raw = (P4SharedAtom.withFallback fallback).eval raw := by
  rw [withFallback, P4SharedAtom.withFallback, comp_eval, comp_eval, packet_same]

#print axioms read_same
#print axioms packet_same
#print axioms code_same
#print axioms with_fallback_same

end D5.S0.Rewriting.P4AtomSingleTest
