import ProofTermAST
import PairHalf
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CompactReplay

open Nat.Partrec (Code)
open D5.S0.Computability.WordNetwork (Word)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd lit arg inc comp pair
  pred add add_value sub sub_value repeatStep from D5.S0.Rewriting.TypedSKRunCode
open P4PairHalf (halve_value)

private def radix : Nat := 4096

/-- All words are retained, including explicit blanks at either end. -/
def content : List Word → Nat
  | [] => 0
  | w :: ws => w.val + radix * content ws

def side (ws : List Word) : Nat := Nat.pair ws.length (content ws)

theorem content_bound (ws : List Word) : content ws < 4096 ^ ws.length := by
  induction ws with
  | nil => decide
  | cons w ws ih =>
    simp only [content, radix, List.length_cons, Nat.pow_succ]
    have bound := w.isLt
    omega

theorem side_bound (ws : List Word) : side ws < (4096 ^ ws.length + ws.length + 1) ^ 2 := by
  have packed := content_bound ws
  let base := 4096 ^ ws.length + ws.length + 1
  have left : ws.length < base := by dsimp [base]; omega
  have right : content ws < base := by dsimp [base]; omega
  have h : max ws.length (content ws) + 1 ≤ base := by
    exact Nat.succ_le_of_lt (max_lt left right)
  exact (Nat.pair_lt_max_add_one_sq _ _).trans_le (Nat.pow_le_pow_left h 2)

private def half : Scalar := comp fst P4PairHalf.halve

private theorem half_value (n : Nat) : Scalar.value half n = n / 2 := by
  simp [half, comp, fst, halve_value]

private theorem repeated_halving (n k : Nat) :
    ((Scalar.value half)^[k]) n = n / 2 ^ k := by
  induction k with
  | zero => simp
  | succ m ih =>
    rw [Function.iterate_succ_apply', half_value, ih, Nat.div_div_eq_div_mul, Nat.pow_succ]

private def quotient : Scalar := comp (repeatStep half) (pair arg (lit 12))
private def doubling : Scalar := add arg arg
private theorem double_value (n : Nat) : Scalar.value doubling n = 2 * n := by
  simp only [doubling, add_value, arg, id_eq]
  omega
private theorem repeated_double (n k : Nat) :
    ((Scalar.value doubling)^[k]) n = 2 ^ k * n := by
  induction k with
  | zero => simp
  | succ m ih =>
    rw [Function.iterate_succ_apply', double_value, ih, Nat.pow_succ]
    ring

private def timesRadix : Scalar := comp (repeatStep doubling) (pair arg (lit 12))
private theorem times_value (n : Nat) : Scalar.value timesRadix n = radix * n := by
  simp [timesRadix, comp, repeatStep, pair, arg, lit, repeated_double, radix]
private theorem quotient_value (n : Nat) : Scalar.value quotient n = n / radix := by
  simp [quotient, comp, repeatStep, pair, arg, lit, repeated_halving, radix]

private def peel : Scalar := comp quotient snd
private def count : Scalar := comp pred fst
private def head : Scalar := sub snd (comp timesRadix peel)
private def tail : Scalar := pair count peel
private def cons : Scalar :=
  pair (comp inc (comp fst snd)) (add (comp timesRadix (comp snd snd)) fst)

def popHead : Code := Scalar.code head
def popTail : Code := Scalar.code tail
def push : Code := Scalar.code cons

private theorem quotient_cons (w : Word) (ws : List Word) :
    content (w :: ws) / radix = content ws := by
  have bound : w.val < radix := w.isLt
  simp only [content, Nat.add_comm w.val, Nat.mul_add_div (by decide : 0 < radix),
    Nat.div_eq_of_lt bound, Nat.add_zero]

theorem head_exact (ws : List Word) :
    popHead.eval (side ws) = Part.some (ws.headD 0).val := by
  rw [popHead, Scalar.correct]
  simp only [head, sub_value, peel, comp, snd, side, Nat.unpair_pair, times_value, quotient_value]
  cases ws with
  | nil => rfl
  | cons a as =>
    rw [quotient_cons]
    simp [content]

theorem tail_exact (ws : List Word) : popTail.eval (side ws) = Part.some (side ws.tail) := by
  rw [popTail, Scalar.correct]
  simp only [tail, pair, count, peel, comp, pred, fst, snd, side, Nat.unpair_pair, quotient_value]
  cases ws with
  | nil => rfl
  | cons w rest => rw [quotient_cons]; rfl

theorem push_exact (w : Word) (ws : List Word) :
    push.eval (Nat.pair w.val (side ws)) = Part.some (side (w::ws)) := by
  rw [push, Scalar.correct]
  simp [cons, pair, comp, inc, fst, snd, add_value, times_value, side, content, Nat.add_comm]

#print axioms head_exact
#print axioms tail_exact
#print axioms push_exact
#print axioms side_bound
end D5.S0.Rewriting.P4CompactReplay
