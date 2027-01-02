import BitmapRoundCode
import PairBoundaryCode
import TypeFieldSequence

set_option autoImplicit false

namespace Roadmap45.NumericWorld

open Nat.Partrec (Code)
open D5.S0.Rewriting
open TypedSK (Ty)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open P4WorldIndices (world)
open private cons from TypeFieldSequence
open private powerOfTwo power_value from BitmapRoundCode
open private lessFlag lessFlag_value from PairBoundaryCode
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit inc fst snd comp pair
  dispatch dispatch_value repeatStep pred sub sub_value from D5.S0.Rewriting.TypedSKRunCode

private def first (f : Scalar) := comp fst f
private def second (f : Scalar) := comp snd f
private def consCode (a rest : Scalar) := pair (lit 1) (pair a rest)
private def head (xs : Scalar) := first (second xs)
private def tail (xs : Scalar) := second (second xs)
private def width := first snd
private def address := first (second snd)
private def found := second (second snd)
private def afterWidth := comp pred width
private def half := comp powerOfTwo afterWidth
private def skip := comp lessFlag (pair address half)

private def state (rest : List Ty) (n : Nat) (acc : List Ty) : Nat :=
  Nat.pair (pack rest) (Nat.pair rest.length (Nat.pair n (pack acc)))

private def next (n saved : Scalar) :=
  pair (tail fst) (pair afterWidth (pair n saved))

private def step : Scalar :=
  dispatch fst arg
    (dispatch skip (next (sub address half) (consCode (head fst) found))
      (next address found))

private theorem step_nil (n : Nat) (xs : List Ty) :
    Scalar.value step (state [] n xs) = state [] n xs := by
  simp [step, dispatch_value, state, pack, fst, arg]

private theorem step_cons (a : Ty) (rest : List Ty) (n : Nat) (acc : List Ty) :
    Scalar.value step (state (a :: rest) n acc) =
      if n < 2 ^ rest.length then state rest n acc else state rest (n - 2 ^ rest.length) (a :: acc) := by
  have live := TypeFieldSequence.pack_nonempty a rest
  simp only [step, dispatch_value, state, fst, Nat.unpair_pair, live, ite_false, skip, comp, pair,
    address, first, second, snd, half, afterWidth, width, List.length_cons, pred,
    Nat.add_sub_cancel, power_value, lessFlag_value, next, tail, head, found, sub_value]
  by_cases small : n < 2 ^ rest.length
  · simp [small, pack, cons]
  · simp [small, consCode, lit, pack, cons, pair]

private def listStep : Scalar :=
  dispatch fst arg (pair (tail fst) (consCode (head fst) snd))

private theorem list_step (a : Ty) (xs acc : List Ty) :
    Scalar.value listStep (Nat.pair (pack (a::xs)) (pack acc)) =
      Nat.pair (pack xs) (pack (a::acc)) := by
  have live := TypeFieldSequence.pack_nonempty a xs
  change Nat.pair 1 (Nat.pair (ast a) (pack xs)) ≠ 0 at live
  simp [listStep, dispatch_value, comp, fst, snd, head, tail, first, second, consCode,
    live, pack, cons, pair, lit]

private theorem reverse_exact (xs acc : List Ty) (fuel : Nat) (enough : xs.length ≤ fuel) :
    (((Scalar.value listStep)^[fuel]) (Nat.pair (pack xs) (pack acc))).unpair.2 =
      pack (xs.reverse ++ acc) := by
  induction xs generalizing acc fuel with
  | nil =>
    have stopped : Scalar.value listStep (Nat.pair (pack []) (pack acc)) =
        Nat.pair (pack []) (pack acc) := by simp [listStep, dispatch_value, pack, fst, arg]
    rw [Function.iterate_fixed stopped]
    simp
  | cons a xs ih =>
    cases fuel with
    | zero => simp at enough
    | succ fuel =>
      rw [Function.iterate_succ_apply, list_step, ih _ _ (by simpa using enough)]
      simp [List.reverse_cons, List.append_assoc]

private theorem collect (u : List Ty) (n : Nat) (acc : List Ty) :
    ∃ rest, ((Scalar.value step)^[u.length]) (state u n acc) =
      state [] rest ((world u n).reverse ++ acc) := by
  induction u generalizing n acc with
  | nil => exact ⟨n,rfl⟩
  | cons a u ih =>
    rw [List.length_cons, Function.iterate_succ_apply, step_cons]
    by_cases small : n < 2 ^ u.length
    · rw [ite_eq_left small]
      simpa only [world, ite_eq_left small] using ih n acc
    · rw [ite_eq_right small]
      simpa only [world, ite_eq_right small, List.reverse_cons, List.append_assoc, List.cons_append,
        List.nil_append] using ih (n - 2 ^ u.length) (a :: acc)

private def initialization : Scalar := pair fst (pair (first snd) (pair (second snd) (lit 0)))
private def sweep := comp (repeatStep step) (pair initialization (first snd))
private def backward := comp found sweep
private def restored :=
  comp snd (comp (repeatStep listStep) (pair (pair backward (lit 0)) (first snd)))

def read : Code := Scalar.code restored

/-- Recover the original ordered world directly from the packed formula list,
its length, and the numerical world address. -/
theorem exact_world (u : List Ty) (n : Nat) :
    read.eval (Nat.pair (pack u) (Nat.pair u.length n)) = Part.some (pack (world u n)) := by
  let input := Nat.pair (pack u) (Nat.pair u.length n)
  have firstPass : Scalar.value backward input = pack (world u n).reverse := by
    obtain ⟨rest, h⟩ := collect u n []
    change Scalar.value backward (Nat.pair (pack u) (Nat.pair u.length n)) = _
    simp only [backward, sweep, repeatStep, initialization, comp, pair, fst, snd, lit,
      first, second, Nat.unpair_pair]
    change Scalar.value found (((Scalar.value step)^[u.length]) (state u n [])) = _
    rw [h]
    simp [found, state, comp, second, snd]
  have width_sound (u : List Ty) (n : Nat) : (world u n).length ≤ u.length := by
    induction u generalizing n with
    | nil => rfl
    | cons a u ih =>
      simp only [world]
      split <;> simp only [List.length_cons] <;> have := ih n <;> have := ih (n - 2 ^ u.length) <;> omega
  have widthEq : Scalar.value (first snd) input = u.length := by
    simp [first, comp, fst, snd, input]
  rw [read, Scalar.correct]
  change Part.some (Scalar.value restored input) = _
  have atWidth : Scalar.value (first snd) input = u.length := widthEq
  simp only [restored, comp, pair, repeatStep, Nat.unpair_pair, lit, firstPass, atWidth]
  simp only [snd]
  change Part.some (((Scalar.value listStep)^[u.length])
    (Nat.pair (pack (world u n).reverse) (pack []))).unpair.2 = _
  rw [reverse_exact _ [] _ (by simpa using width_sound u n), List.reverse_reverse, List.append_nil]

#print axioms exact_world

end Roadmap45.NumericWorld
