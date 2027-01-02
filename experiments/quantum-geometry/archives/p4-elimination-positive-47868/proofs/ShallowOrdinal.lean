import FactoredRules
import FormulaTableReads
import PairBoundaryCode
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4ShallowOrdinal

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open private cons from TypeFieldSequence
open private equalFlag equalFlag_value from PairBoundaryCode
open private formulaIndex from WorldIndices
open private ranked from FactoredRules
open private Scalar Scalar.value Scalar.code Scalar.correct arg lit inc fst snd comp pair
  dispatch dispatch_value repeatStep from D5.S0.Rewriting.TypedSKRunCode

private def cursor (needle : Nat) (rows : List Ty) (offset hit : Nat) : Nat :=
  Nat.pair (pack rows) (Nat.pair needle (Nat.pair offset hit))

private def remaining : Scalar := fst
private def needleValue : Scalar := comp fst snd
private def pos : Scalar := comp fst (comp snd snd)
private def matchPos : Scalar := comp snd (comp snd snd)
private def headAst : Scalar := comp fst (comp snd remaining)
private def tailRows : Scalar := comp snd (comp snd remaining)
private def same : Scalar := comp equalFlag (pair needleValue headAst)
private def step : Scalar :=
  let next := comp inc pos
  dispatch matchPos
    (dispatch remaining arg
      (dispatch same
        (pair tailRows (pair needleValue (pair next (lit 0))))
        (pair remaining (pair needleValue (pair pos next)))))
    arg

private def scalar : Scalar :=
  let payload := fst
  let count := comp snd snd
  let needle := comp fst snd
  let init := pair fst (pair needle (pair (lit 0) (lit 0)))
  comp matchPos (comp (repeatStep step) (pair init count))

def code : Code := Scalar.code scalar

private theorem step_empty (needle pos : Nat) :
    Scalar.value step (cursor needle [] pos 0) = cursor needle [] pos 0 := by
  simp [step, cursor, pack, dispatch_value, matchPos, remaining, comp, fst, snd, arg]

private theorem step_hit (needle pos hit : Nat) (rows : List Ty) (h : hit ≠ 0) :
    Scalar.value step (cursor needle rows pos hit) = cursor needle rows pos hit := by
  simp [step, cursor, dispatch_value, matchPos, comp, snd, h, arg]

private theorem step_cons (wanted head : Ty) (tail : List Ty) (offset : Nat) :
    Scalar.value step (cursor (ast wanted) (head :: tail) offset 0) =
      if wanted = head then cursor (ast wanted) (head :: tail) offset (offset + 1)
      else cursor (ast wanted) tail (offset + 1) 0 := by
  have nonempty : Nat.pair 1 (Nat.pair (ast head) (pack tail)) ≠ 0 :=
    TypeFieldSequence.pack_nonempty head tail
  by_cases hit : wanted = head
  · subst head
    simp [step, cursor, dispatch_value, same, equalFlag_value, headAst, tailRows,
      matchPos, remaining, needleValue, pos, comp, fst, snd, pair, lit, inc, pack, cons, nonempty]
  · have different : ast wanted ≠ ast head := fun e => hit (TypeFieldAST.ast_injective e)
    simp [step, cursor, dispatch_value, same, equalFlag_value, headAst, tailRows,
      matchPos, remaining, needleValue, pos, comp, fst, snd, pair, lit, inc, pack, cons, nonempty, different, hit]

private theorem scan (wanted : Ty) (rows : List Ty) (offset fuel : Nat)
    (enough : rows.length ≤ fuel) :
    Scalar.value matchPos (((Scalar.value step)^[fuel]) (cursor (ast wanted) rows offset 0)) =
      if wanted ∈ rows then offset + rows.idxOf wanted + 1 else 0 := by
  induction rows generalizing fuel offset with
  | nil =>
    rw [Function.iterate_fixed (step_empty _ _)]
    simp [cursor, matchPos, comp, snd]
  | cons head tail ih =>
    cases fuel with
    | zero => simp at enough
    | succ k =>
      have enoughTail : tail.length ≤ k := by simpa using enough
      rw [Function.iterate_succ_apply, step_cons]
      by_cases hit : wanted = head
      · subst head
        rw [ite_eq_left rfl, Function.iterate_fixed (step_hit _ _ _ _ (Nat.succ_ne_zero offset))]
        simp [cursor, matchPos, comp, snd]
      · rw [ite_eq_right hit, ih _ _ enoughTail]
        simp [hit, Ne.symm hit, Nat.add_comm, Nat.add_left_comm]

theorem rank_value (rows : List Ty) (wanted : Ty) (fuel : Nat) (enough : rows.length ≤ fuel) :
    Scalar.value scalar (Nat.pair (pack rows) (Nat.pair (ast wanted) fuel)) =
      ranked rows wanted := by
  simp only [scalar, comp, pair, fst, snd, lit, repeatStep, Nat.unpair_pair]
  have exactScan := scan wanted rows 0 fuel enough
  change Scalar.value matchPos (((Scalar.value step)^[fuel])
    (cursor (ast wanted) rows 0 0)) = _
  rw [exactScan]
  by_cases present : wanted ∈ rows <;> simp [ranked, formulaIndex, present]

/-- The first present coordinate is one-based, while absence is zero. The
tagged AST list can contain a zero atom or repeated values. -/
theorem code_exact (rows : List Ty) (wanted : Ty) (fuel : Nat) (enough : rows.length ≤ fuel) :
    code.eval (Nat.pair (pack rows) (Nat.pair (ast wanted) fuel)) = Part.some (ranked rows wanted) := by
  rw [code, Scalar.correct, rank_value rows wanted fuel enough]

#print axioms code_exact

end D5.S0.Rewriting.P4ShallowOrdinal

