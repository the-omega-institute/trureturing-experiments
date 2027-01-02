import EvalLaws
import CompactIntro
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CompactPremise

open Nat.Partrec (Code)
open TypedSK (Ty)
open P4CompactRowRead (wire read reads_row)
open P4FactoredRules (row)
open private ranked choiceFromColumn from FactoredRules
open private Choice Choice.mk Choice.article enable getBit bit_value premises from BitmapRoundCode
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit inc fst snd comp pair choose
  sub sub_value add add_value from D5.S0.Rewriting.TypedSKRunCode
open P4AddressCode (premises_eval)

/-- Input: ((old marks, cached world base), (domain ordinal, arrow ordinal)). -/
private def base : Scalar := comp snd fst
private def domain : Scalar := comp fst snd
private def arrow : Scalar := comp snd snd
private def offset : Scalar := sub arrow (lit 1)
private def readOld : Scalar :=
  comp premises (pair (comp fst fst) (pair (add base offset) (add base domain)))
private def hit : Scalar := choose arrow (lit 0) (choose readOld (lit 0) (add domain (lit 3)))

def evaluate : Code := Scalar.code hit

theorem evaluates (old offsetAt ordinal a : Nat) :
    evaluate.eval (Nat.pair (Nat.pair old offsetAt) (Nat.pair ordinal a)) =
      Part.some (if a ≠ 0 ∧ (old.testBit (offsetAt + (a-1)) &&
        old.testBit (offsetAt + ordinal)) then ordinal+3 else 0) := by
  rw [evaluate, Scalar.correct]
  have val : Scalar.value readOld (Nat.pair (Nat.pair old offsetAt) (Nat.pair ordinal a)) =
    if old.testBit (offsetAt + (a-1)) && old.testBit (offsetAt + ordinal) then 1 else 0 := by
    simp only [readOld, comp, pair, add_value, offset, sub_value, base, domain, arrow, fst, snd, lit,
      Nat.unpair_pair]
    exact Part.some_inj.mp ((Scalar.correct premises _).symm.trans (premises_eval _ _ _))
  simp only [hit, choose, arrow, comp, fst, snd, domain, Nat.unpair_pair, lit,
    add_value, val]
  by_cases h : a = 0
  · simp [h]
  · cases old.testBit (offsetAt + (a-1)) <;>
      cases old.testBit (offsetAt+ordinal) <;>
      simp [h]

private def packedColumn : Code := .comp P4PairPredecessor.code
  (.comp read (.pair (.comp .left .right) (.comp (.comp .succ .succ) (.comp .right .right))))

-- Input: ((old bitmap, cached world base), (target row, zero-based domain ordinal)).
def readThenCheck : Code := .comp evaluate (.pair .left (.pair (.comp .right .right) packedColumn))

private theorem column_at (u : List Ty) (target : Ty) (i : Fin u.length) :
    (row u target)[i.val + 2]? = some (ranked u (.arr (u.get i) target)) := by
  have x : ((u.map fun a => ranked u (.arr a target))[i.val]?) =
      some (ranked u (.arr (u.get i) target)) := by
    simp only [List.getElem?_map, List.getElem?_eq_getElem i.isLt, Option.map_some]
    rfl
  cases target with
  | atom n =>
    simp only [row, List.cons_append, List.nil_append, List.getElem?_cons_succ,
      show i.val + 2 = i.val.succ.succ from rfl]
    exact x
  | arr a b =>
    simp only [row, List.cons_append, List.nil_append, List.getElem?_cons_succ,
      show i.val + 2 = i.val.succ.succ from rfl]
    exact x

theorem matches_source (u : List Ty) (w : Nat) (target : Ty) (i : Fin u.length) (old : Nat) :
    readThenCheck.eval (Nat.pair (Nat.pair old (w*u.length)) (Nat.pair (wire u target) i.val)) =
      let c := choiceFromColumn u.length w i.val (ranked u (.arr (u.get i) target))
      Part.some (if enable old c then (Choice.article c) else 0) := by
  let x := Nat.pair (Nat.pair old (w*u.length)) (Nat.pair (wire u target) i.val)
  have arrowAt : (row u target)[i.val+2]? = some (ranked u (.arr (u.get i) target)) :=
    column_at u target i
  have col : packedColumn.eval x = Part.some (ranked u (.arr (u.get i) target)) := by
    simp only [packedColumn, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection, x, Nat.unpair_pair,
      Part.bind_some]
    have succ_eval (n : Nat) : Code.succ.eval n = Part.some (n+1) := rfl
    simp only [succ_eval, Part.bind_some, Part.map_some]
    change (read.eval (Nat.pair (wire u target) (i.val + 2))).bind P4PairPredecessor.code.eval = _
    rw [reads_row, arrowAt]
    change (Part.some (ranked u (.arr (u.get i) target)+1)).bind
      (fun y : Nat => P4PairPredecessor.code.eval y) = _
    rw [Part.bind_some, P4PairPredecessor.code_eval]
    simp
  change readThenCheck.eval x = _
  have front : Code.left.eval x = Part.some (Nat.pair old (w*u.length)) := by
    simp only [x, Roadmap45.EvalLaws.firstProjection, Nat.unpair_pair]
  have number : (.comp .right .right : Code).eval x = Part.some i.val := by
    simp only [Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.secondProjection, x, Nat.unpair_pair, Part.bind_some]
  simp only [readThenCheck, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, front, number, col, Part.bind_some, Part.map_some]
  rw [evaluates]
  change Part.some (if ranked u (.arr (u.get i) target) ≠ 0 ∧
      (old.testBit (w*u.length + (ranked u (.arr (u.get i) target)-1)) &&
       old.testBit (w*u.length + i.val)) then i.val+3 else 0) = _
  generalize ranked u ((u.get i).arr target) = y
  cases y with
  | zero => simp [choiceFromColumn, enable]
  | succ z =>
    simp only [choiceFromColumn, enable, Nat.add_one_ne_zero, ite_false, Nat.succ_sub_one,
      Bool.and_eq_true, ne_eq, not_false_eq_true, true_and, decide_true]
    simp

#print axioms evaluates
#print axioms matches_source
end D5.S0.Rewriting.P4CompactPremise
