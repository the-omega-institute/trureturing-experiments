import Batteries.Tactic.OpenPrivate
import D5.S0.Rewriting.TypedSKRunCode
import PairBoundaryCode

set_option autoImplicit false

namespace D5.S0.Rewriting.P4FormulaIndex
open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit inc fst snd comp pair
  choose repeatStep from D5.S0.Rewriting.TypedSKRunCode
open private equalFlag equalFlag_value from PairBoundaryCode

/-- A list has an independent length. A zero at the tail is a value. -/
private def chain : List Nat → Nat
  | [] => 0
  | a :: as => Nat.pair a (chain as)

def pack (rows : List Nat) : Nat := Nat.pair rows.length (chain rows)

private def cursor (needle data i hit : Nat) : Nat :=
  Nat.pair needle (Nat.pair data (Nat.pair i hit))

private def queue : Scalar := comp fst snd
private def progress : Scalar := comp snd snd
private def currentPosition : Scalar := comp fst progress
private def matchedPosition : Scalar := comp snd progress
private def matchHead : Scalar := comp equalFlag (pair fst (comp fst queue))
private def nextPosition : Scalar := comp inc currentPosition
private def remember : Scalar :=
  pair fst (pair queue (pair currentPosition nextPosition))
private def advance : Scalar :=
  pair fst (pair (comp snd queue) (pair nextPosition (lit 0)))
private def step : Scalar := choose matchedPosition (choose matchHead advance remember) arg
private def start : Scalar := pair fst (pair (comp snd snd) (pair (lit 0) (lit 0)))
private def lengthArg : Scalar := comp fst snd
private def find : Scalar := comp matchedPosition (comp (repeatStep step) (pair start lengthArg))

private theorem step_found (needle data pos hit : Nat) (nonzero : hit ≠ 0) :
    Scalar.value step (cursor needle data pos hit) = cursor needle data pos hit := by
  simp only [step, choose, matchedPosition, progress, cursor, comp, snd, Nat.unpair_pair]
  simp [nonzero, arg]

private theorem step_cons (needle a pos : Nat) (rest : List Nat) :
    Scalar.value step (cursor needle (chain (a :: rest)) pos 0) =
      if a = needle then cursor needle (chain (a :: rest)) pos (pos+1)
      else cursor needle (chain rest) (pos+1) 0 := by
  by_cases correct : a = needle
  · subst a
    simp only [step, choose, matchedPosition, progress, cursor, comp, snd, Nat.unpair_pair,
      ite_true, matchHead, queue, pair, fst, chain, equalFlag_value, eq_self,
      Nat.one_ne_zero, ite_false, remember, currentPosition, nextPosition, inc]
  · have neq : needle ≠ a := Ne.symm correct
    simp only [step, choose, matchedPosition, progress, cursor, comp, snd, Nat.unpair_pair,
      ite_true, matchHead, queue, pair, fst, chain, equalFlag_value, neq, ite_false,
      advance, nextPosition, currentPosition, inc, lit, correct]

private theorem later_equal (needle data pos hit fuel : Nat) (nonzero : hit ≠ 0) :
    ((Scalar.value step)^[fuel]) (cursor needle data pos hit) = cursor needle data pos hit := by
  induction fuel with
  | zero => rfl
  | succ fuel ih => rw [Function.iterate_succ_apply', ih, step_found _ _ _ _ nonzero]

private theorem step_rounds (needle : Nat) (rows : List Nat) (offset : Nat) :
    (Scalar.value matchedPosition) (((Scalar.value step)^[rows.length])
      (cursor needle (chain rows) offset 0)) =
      ((rows.findIdx? (· == needle)).map (fun i => offset+i+1)).getD 0 := by
  induction rows generalizing offset with
  | nil => simp [matchedPosition, progress, comp, snd, cursor]
  | cons a rest ih =>
    simp only [List.length_cons, Function.iterate_succ_apply, step_cons, List.findIdx?_cons]
    by_cases h : a = needle
    · simp only [h, eq_self, beq_self_eq_true, ite_true, Option.map_some, Option.getD_some,
        Nat.add_zero]
      rw [later_equal _ _ _ _ _ (Nat.succ_ne_zero offset)]
      simp [matchedPosition, progress, comp, snd, cursor]
    · simp only [h, beq_eq_false_iff_ne.mpr h, ite_false]
      rw [ih]
      cases rest.findIdx? (· == needle) <;> simp [Nat.add_comm, Nat.add_left_comm]

/-- Zero means no match. A positive result is one plus the first matching address. -/
def search : Code := Scalar.code find

theorem search_first (needle : Nat) (rows : List Nat) :
    search.eval (Nat.pair needle (pack rows)) =
      Part.some (((rows.findIdx? (· == needle)).map (· + 1)).getD 0) := by
  rw [search, Scalar.correct]
  simp only [find, comp, repeatStep, pair, start, lengthArg, fst, snd, Nat.unpair_pair,
    lit, pack]
  simpa only [Nat.zero_add, cursor] using congrArg Part.some (step_rounds needle rows 0)

#print axioms search_first

def main : IO Unit := do
  let big := 2^511+17
  let tests : List (Nat × List Nat × Nat) :=
    [(0, [], 0), (0, [9,0,9,0], 2), (9, [9,8,9], 1), (3, [1,2,4], 0),
      (big, [big+1, 0, big, big], 3), (702807, [1439349079,702807], 2)]
  for (needle, rows, expected) in tests do
    let result := Code.evaln (2^1048576) search (Nat.pair needle (pack rows))
    unless result = some expected do
      throw (IO.userError s!"first match for length {rows.length} returned {result}, expected {expected}")
  IO.println s!"actual fixed code matched {tests.length} lookups, including a 512-bit value"

end D5.S0.Rewriting.P4FormulaIndex

#eval D5.S0.Rewriting.P4FormulaIndex.main
