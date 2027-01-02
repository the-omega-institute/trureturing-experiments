import WideNumeral
import ProofTermFrames
import CheckedCompact
import AbstractWalk

set_option autoImplicit false

namespace Roadmap45.BinaryFrameAppend

open Nat.Partrec (Code)
open D5.S0.Rewriting
open TypedSKCodec (Bits)
open TypedSKValueCodec (bitCode)
open Lax51Proofs.RamToTM (bitsValue)
open P4Radix.ImportWord (word limit bit convert convert_value)
open P4WideDigits (shiftIn shift_value readAt read_at)
open P4WideNumeral (assemble assemble_value)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd comp pair
  add add_value dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private comp_value from CheckedCompact
open private pair_value from AbstractWalk
open private lessFlag lessFlag_value from PairBoundaryCode
open private pre_fits concat_value from ReplayWire

private def width : Scalar := comp fst snd
private def upper : Scalar := comp snd snd

/-- Keep the input word and its length intact. Conditioned on the length,
insert one original bit into the output block. -/
private def advance (d i : Nat) : Scalar :=
  let digit := comp (readAt d i) fst
  let next := comp (shiftIn d) (pair digit upper)
  dispatch (comp lessFlag (pair (lit i) width)) arg (pair fst (pair width next))

private theorem advance_value (d i a w b : Nat) (inRange : i < 2^d) :
    Scalar.value (advance d i) (Nat.pair (word d a) (Nat.pair w (word d b))) =
      if i < w then Nat.pair (word d a) (Nat.pair w (word d (2*b + bit a i)))
      else Nat.pair (word d a) (Nat.pair w (word d b)) := by
  have digit : Scalar.value (readAt d i) (word d a) = bit a i := read_at d i _ inRange
  have small : bit a i < 2 := Nat.mod_lt _ (by decide)
  simp only [advance, comp_value, dispatch_value, pair_value, lessFlag_value, lit,
    width, upper, fst, snd, Nat.unpair_pair, arg, id_eq, digit, shift_value _ _ _ small]
  by_cases h : i < w <;> simp [h]

/-- Visit high bits first. The final projection keeps only the target block. -/
private def prepend (d : Nat) : Nat → Scalar
  | 0 => upper
  | i+1 => comp (prepend d i) (advance d i)

private theorem mod_split (a i : Nat) :
    a % (2^(i+1)) = bit a i * 2^i + a % 2^i := by
  have combine := Nat.mod_add_div (a % (2^i * 2)) (2^i)
  rw [Nat.mod_mul_right_mod, Nat.mod_mul_right_div_self] at combine
  rw [pow_succ]
  simpa [bit, Nat.add_comm, Nat.mul_comm] using combine.symm

private theorem prepend_value (d n a w b : Nat) (bound : n ≤ 2^d) :
    Scalar.value (prepend d n) (Nat.pair (word d a) (Nat.pair w (word d b))) =
      word d (b * 2^(min n w) + a % 2^(min n w)) := by
  induction n generalizing b with
  | zero => simp [prepend, upper, comp_value, snd, Nat.mod_one]
  | succ n ih =>
    rw [prepend, comp_value, advance_value _ _ _ _ _ (by omega)]
    by_cases present : n < w
    · rw [ite_eq_left present, ih _ (by omega), min_eq_left (Nat.le_of_lt present),
        min_eq_left (Nat.succ_le_of_lt present), mod_split, pow_succ]
      congr 1
      ring
    · rw [ite_eq_right present, ih _ (by omega), min_eq_right (Nat.le_of_not_gt present),
        min_eq_right (by omega : w ≤ n+1)]

private def sizeA : Scalar := comp fst fst
private def sizeB : Scalar := comp fst snd
private def dataA : Scalar := comp snd fst
private def dataB : Scalar := comp snd snd

private def numericalCat (d : Nat) : Scalar :=
  let load := pair (comp (convert d) dataA) (pair sizeA (comp (convert d) dataB))
  let place := comp (prepend d (2^d)) load
  pair (add sizeA sizeB) (comp (assemble d) place)

def append (d : Nat) : Code := Scalar.code (numericalCat d)

theorem append_exact (d : Nat) (a b : Bits) (fits : (a ++ b).length ≤ 2^d) :
    (append d).eval (Nat.pair (bitCode a) (bitCode b)) = Part.some (bitCode (a ++ b)) := by
  have fa : a.length ≤ 2^d := by simp only [List.length_append] at fits; omega
  have fb : b.length ≤ 2^d := by simp only [List.length_append] at fits; omega
  have data_fit (xs : Bits) (xs_fit : xs.length ≤ 2^d) : bitsValue xs < limit d :=
    (pre_fits xs).trans_le (Nat.pow_le_pow_right (by decide : 0 < (2:Nat)) xs_fit)
  rw [append, Scalar.correct]
  simp only [numericalCat, comp_value, pair_value, add_value, sizeA, sizeB, dataA, dataB,
    bitCode, fst, snd, Nat.unpair_pair, convert_value _ _ (data_fit a fa),
    convert_value _ _ (data_fit b fb), prepend_value _ _ _ _ _ (Nat.le_refl _),
    min_eq_right fa, Nat.mod_eq_of_lt (pre_fits a)]
  have same : bitsValue b * 2^a.length + bitsValue a = bitsValue (a ++ b) := by
    simp only [concat_value]; ring
  rw [same, assemble_value _ _ (data_fit _ fits), List.length_append]

#print axioms append_exact

end Roadmap45.BinaryFrameAppend
