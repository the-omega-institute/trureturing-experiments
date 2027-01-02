import PairBoundaryCode
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4PairPredecessor

open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd comp pair pred
  dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode

/-- The preceding point in a pairing shell requires at most one component
predecessor, except for the zero corner. -/
private theorem predecessorPair (a b : Nat) :
    Nat.pair a b - 1 =
      if a < b then
        if a = 0 then Nat.pair (b - 1) (b - 1) else Nat.pair (a - 1) b
      else
        if b = 0 then (if a = 0 then 0 else Nat.pair (a - 1) a) else Nat.pair a (b - 1) := by
  by_cases less : a < b
  · by_cases zero : a = 0
    · subst a
      cases b with
      | zero => omega
      | succ b =>
        simp only [ite_eq_left less, ite_true, Nat.succ_sub_one, eq_self]
        simp only [Nat.pair, ite_eq_left less, lt_irrefl, ite_false]
        have eq : (b+1)*(b+1) = b*b + b + b + 1 := by ring
        omega
    · have smaller : a - 1 < b := by omega
      simp only [ite_eq_left less, ite_eq_right zero, Nat.pair, ite_eq_left smaller]
      omega
  · by_cases zero : b = 0
    · subst b
      cases a with
      | zero => decide
      | succ a =>
        simp only [Nat.not_lt_zero, ite_false, eq_self, ite_true, Nat.succ_ne_zero,
          Nat.succ_sub_one, Nat.pair, Nat.lt_succ_self, Nat.add_zero]
        omega
    · have smaller : ¬ a < b - 1 := by omega
      simp only [ite_eq_right less, ite_eq_right zero, Nat.pair, ite_eq_right smaller]
      omega

/-- Replace a predecessor with a traversal to one component of the paired
input. The same construction may be nested without increasing the input. -/
private def throughPair (decrement : Scalar) : Scalar :=
  let beforeA := comp decrement fst
  let beforeB := comp decrement snd
  dispatch lessFlag
    (dispatch snd (dispatch fst (lit 0) (pair beforeA fst)) (pair fst beforeB))
    (dispatch fst (comp (pair arg arg) beforeB) (pair beforeA snd))

private theorem throughPair_value (decrement : Scalar)
    (correct : ∀ n, Scalar.value decrement n = n - 1) (n : Nat) :
    Scalar.value (throughPair decrement) n = n - 1 := by
  obtain ⟨a, b, rfl⟩ : ∃ a b, Nat.pair a b = n :=
    ⟨n.unpair.1, n.unpair.2, Nat.pair_unpair n⟩
  rw [predecessorPair]
  simp only [throughPair, dispatch_value, lessFlag_value, comp, fst, snd, pair, lit,
    Nat.unpair_pair, correct, arg, id_eq]
  by_cases h : a < b <;> simp [h]

private theorem original_pred (n : Nat) : Scalar.value pred n = n - 1 := rfl

/-- The fallback unary predecessor receives a component twice extracted
from a pairing shell. Its argument is at most the fourth root of the input. -/
def fast : Scalar := throughPair (throughPair pred)

theorem fast_value (n : Nat) : Scalar.value fast n = n - 1 :=
  throughPair_value _ (throughPair_value _ original_pred) n

def code : Code := Scalar.code fast

theorem code_eval (n : Nat) : code.eval n = Part.some (n - 1) := by
  rw [code, Scalar.correct, fast_value]

#print axioms code_eval

end D5.S0.Rewriting.P4PairPredecessor
