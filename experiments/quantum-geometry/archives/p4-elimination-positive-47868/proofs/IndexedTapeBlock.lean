import Digits
import SharedROM
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedTapeBlock

open Nat.Partrec (Code)
open D5.S0.Rewriting.P4Radix
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd comp pair
  dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode
open private constant constant_value from SharedROM

private def leftOf (coordinate : Scalar) (middle : Nat) : Scalar :=
  comp lessFlag (pair coordinate (constant middle))

/-- The current interval is a property of the generated code.
The input address does not change on a descent. -/
private def readAt : Nat → Nat → Scalar
  | 0, _ => snd
  | d+1, base =>
    let middle := base + 2^d
    let low := pair fst (comp fst snd)
    let high := pair fst (comp snd snd)
    dispatch (leftOf fst middle) (comp (readAt d middle) high) (comp (readAt d base) low)

def readDigit (d : Nat) : Scalar := readAt d 0

def changedDigit (f : Nat → Nat) (index digit : Nat) (i : Nat) :=
  if i = index then digit else f i

private def coordinate : Scalar := comp fst fst

private def writeAt : Nat → Nat → Scalar
  | 0, _ => comp snd fst
  | d+1, base =>
    let middle := base + 2^d
    let low := pair fst (comp fst snd)
    let high := pair fst (comp snd snd)
    dispatch (leftOf coordinate middle)
      (pair (comp fst snd) (comp (writeAt d middle) high))
      (pair (comp (writeAt d base) low) (comp snd snd))

def writeDigit (d : Nat) : Scalar := writeAt d 0

private theorem read_at_correct (d base : Nat) (f : Nat → Nat) (i : Nat)
    (start : base ≤ i) (inside : i < base + 2^d) :
    Scalar.value (readAt d base) (Nat.pair i (Digits.block d f)) = f (i-base) := by
  induction d generalizing base i f with
  | zero =>
    have first : i = base := by simp at inside; omega
    simp [first, readAt, Digits.block, snd]
  | succ d lower =>
    have room : i < base + (2^d + 2^d) := by simpa [Nat.pow_succ, Nat.mul_two] using inside
    simp only [readAt, Digits.block, dispatch_value, leftOf, comp, pair, fst, snd, constant_value,
      Nat.unpair_pair, lessFlag_value]
    by_cases half : i < base + 2^d
    · simp only [half, ite_true, one_ne_zero, ite_false]
      exact lower base f i start half
    · simp only [half, ite_false, eq_self, ite_true]
      rw [lower (base+2^d) (fun k => f (2^d+k)) i (by omega) (by omega)]
      congr 1
      omega

theorem read_digit_correct (d : Nat) (f : Nat → Nat) (i : Nat) (inside : i < 2^d) :
    (Scalar.code (readDigit d)).eval (Nat.pair i (Digits.block d f)) = Part.some (f i) := by
  rw [Scalar.correct, Part.some_inj, readDigit]
  simpa using read_at_correct d 0 f i (by omega) (by simp [inside])

private theorem block_congr (d : Nat) (f g : Nat → Nat)
    (same : ∀ i < 2^d, f i = g i) : Digits.block d f = Digits.block d g := by
  induction d generalizing f g with
  | zero => exact same 0 (by decide)
  | succ d lower =>
    have within : ∀ i < 2^d + 2^d, f i = g i := by
      simpa only [Nat.pow_succ, Nat.mul_two] using same
    simp only [Digits.block, Nat.pair_eq_pair]
    constructor
    · apply lower
      intro i small
      exact within i (by omega)
    · apply lower
      intro i small
      exact within (2^d+i) (by omega)

private theorem write_at_correct (d base : Nat) (f : Nat → Nat) (i word : Nat)
    (start : base ≤ i) (inside : i < base + 2^d) :
    Scalar.value (writeAt d base) (Nat.pair (Nat.pair i word) (Digits.block d f)) =
      Digits.block d (changedDigit f (i-base) word) := by
  induction d generalizing base i f with
  | zero =>
    have first : i = base := by simp at inside; omega
    simp [first, writeAt, Digits.block, comp, snd, fst, changedDigit]
  | succ d lower =>
    have room : i < base + (2^d + 2^d) := by simpa [Nat.pow_succ, Nat.mul_two] using inside
    simp only [writeAt, Digits.block, dispatch_value, leftOf, coordinate, comp, pair, fst, snd,
      constant_value, Nat.unpair_pair, lessFlag_value]
    by_cases half : i < base + 2^d
    · simp only [half, ite_true, one_ne_zero, ite_false]
      rw [lower base f i start half]
      have unchanged : (fun k => changedDigit f (i-base) word (2^d+k)) = (fun k => f (2^d+k)) := by
        funext k
        have no : 2^d+k ≠ i-base := by omega
        simp [changedDigit, no]
      rw [unchanged]
    · simp only [half, ite_false, eq_self, ite_true]
      rw [lower (base+2^d) (fun k => f (2^d+k)) i (by omega) (by omega)]
      have same :
          changedDigit (fun k => f (2^d+k)) (i-(base+2^d)) word =
            (fun k => changedDigit f (i-base) word (2^d+k)) := by
        funext k
        have offset : k = i-(base+2^d) ↔ 2^d+k = i-base := by omega
        simp [changedDigit, offset]
      rw [same]
      have leftPart : Digits.block d f = Digits.block d (changedDigit f (i-base) word) :=
        block_congr d _ _ (fun k within => by
          have no : k ≠ i-base := by omega
          simp [changedDigit, no])
      rw [leftPart]

theorem write_digit_correct (d : Nat) (f : Nat → Nat) (i word : Nat) (inside : i < 2^d) :
    (Scalar.code (writeDigit d)).eval (Nat.pair (Nat.pair i word) (Digits.block d f)) =
      Part.some (Digits.block d (changedDigit f i word)) := by
  rw [Scalar.correct, Part.some_inj, writeDigit]
  simpa using write_at_correct d 0 f i word (by omega) (by simp [inside])

#print axioms read_digit_correct
#print axioms write_digit_correct
end Roadmap45.IndexedTapeBlock
