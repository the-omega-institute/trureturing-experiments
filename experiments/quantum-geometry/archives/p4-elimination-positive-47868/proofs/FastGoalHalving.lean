import WideNumeral
import GoalFieldCodeFast
import AbstractWalk

set_option autoImplicit false
namespace D5.S0.Rewriting.P4FastGoalHalving
open Nat.Partrec (Code)
open P4Radix
open P4Radix.ImportWord (word bit limit convert convert_value)
open P4WideNumeral (assemble assemble_value)
open P4WideDigits (readAt read_at)
open private Scalar Scalar.value Scalar.code Scalar.correct arg lit fst snd comp pair
  guarded choose divide divide_value from D5.S0.Rewriting.TypedSKRunCode
open private block_congr from WideDigits
open private pair_value from AbstractWalk
open private comp_value from CheckedCompact
open private lessFlag lessFlag_value from PairBoundaryCode
open private literal literal_value from StreamJoin
open private choice_value from AbstractWalk
open private guarded from D5.S0.Rewriting.TypedSKRunCode
private theorem guarded_value (flag b : Scalar) (n : Nat) : Scalar.value (guarded flag b) n =
    if Scalar.value flag n = 0 then 0 else Scalar.value b n := rfl

private def boundaryShift : Nat → Scalar
  | 0 => fst
  | d+1 =>
    let word := snd
    let top := fst
    let fromRight := comp (boundaryShift d) (pair top (comp snd word))
    let fromLeft := comp (boundaryShift d) (pair
      (comp (readAt d 0) (comp snd word)) (comp fst word))
    pair fromLeft fromRight

theorem shift_exact (d : Nat) (carry : Nat) (f : Nat → Nat) :
    Scalar.value (boundaryShift d) (Nat.pair carry (Digits.block d f)) =
      Digits.block d (fun j => if j+1 < 2^d then f (j+1) else carry) := by
  induction d generalizing f carry with
  | zero => simp [boundaryShift, fst, Digits.block]
  | succ d ih =>
    simp only [boundaryShift, fst, snd, Digits.block, comp_value, pair_value, Nat.unpair_pair]
    rw [read_at d 0 (fun i => f (2^d+i)) (Nat.two_pow_pos _), ih, ih]
    congr 1
    · apply block_congr
      intro i below
      have hi : i+1 < 2^(d+1) := by rw [pow_succ]; omega
      by_cases inner : i+1 < 2^d
      · simp [hi, inner]
      · have edge : i+1 = 2^d := by omega
        rw [ite_eq_right inner, ite_eq_left hi, edge, Nat.add_zero]
    · apply block_congr
      intro i below
      have iff : 2^d + (i + 1) < 2^(d+1) ↔ i+1 < 2^d := by rw [pow_succ]; omega
      simp only [iff, Nat.add_assoc]

private def shiftDown (d : Nat) : Scalar := comp (boundaryShift d) (pair (lit 0) arg)

private theorem divide_bit (n i : Nat) : bit (n/2) i = bit n (i+1) := by
  simp [bit, Nat.div_div_eq_div_mul, pow_succ, Nat.mul_comm]

private theorem shift_value (d n : Nat) (fit : n < limit d) :
    Scalar.value (shiftDown d) (word d n) = word d (n/2) := by
  simp only [shiftDown, comp_value, pair_value, lit, arg, id_eq, word, shift_exact]
  apply block_congr
  intro i h
  by_cases inRange : i+1 < 2^d
  · simp [inRange, divide_bit]
  · have bound : n < 2^(i+1) := fit.trans_le (Nat.pow_le_pow_right (by decide) (by omega))
    rw [ite_eq_right inRange, divide_bit]
    simp [bit, Nat.div_eq_of_lt bound]

private def binaryHalf (d : Nat) : Scalar :=
  comp (pair (comp (assemble d) (shiftDown d)) (readAt d 0)) (convert d)

private theorem binary_value (d n : Nat) (fit : n < limit d) :
    Scalar.value (binaryHalf d) n = Nat.pair (n/2) (n%2) := by
  simp only [binaryHalf, comp_value, pair_value, convert_value _ _ fit, shift_value _ _ fit,
    assemble_value d _ ((Nat.div_le_self _ _).trans_lt fit)]
  rw [word, read_at d 0 (bit n) (Nat.two_pow_pos _)]
  simp [bit]

/-- Use the checked digit kernel for the parser's practical small window.
The general unbounded half remains the existing arithmetic. -/
def halve : Scalar :=
  choose (comp lessFlag (pair arg (literal 5 (limit 5))))
    (guarded (comp lessFlag (pair (literal 5 (limit 5 - 1)) arg)) P4PairHalf.halve)
    (binaryHalf 5)

theorem halve_value (n : Nat) : Scalar.value halve n = Nat.pair (n/2) (n%2) := by
  by_cases h : n < limit 5
  · simp [halve, choice_value, comp_value, pair_value, lessFlag_value, arg, literal_value, h,
      binary_value _ _ h]
  · have nonSmall : limit 5 - 1 < n := by have p := P4Radix.ImportWord.positive 5; omega
    simp [halve, choice_value, guarded_value, comp_value, pair_value, lessFlag_value, arg,
      literal_value, h, nonSmall, P4PairHalf.halve_value]

#print axioms halve_value
end D5.S0.Rewriting.P4FastGoalHalving
