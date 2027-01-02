import NegativeWireJoin

set_option autoImplicit false
namespace D5.S0.Rewriting.P4NegativeWireBuffer

open Nat.Partrec (Code)
open Lax51Proofs.RamToTM (bitsValue)
open TypedSKCodec (Bits)
open P4NegativeWireJoin (chunkBits radix joinChunks join_value)
open private Scalar Scalar.code Scalar.value Scalar.correct
  arg lit inc fst snd comp pair dispatch dispatch_value add add_value sub sub_value
  from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode
open private powerOfTwo power_value from BitmapRoundCode

/-- Two 14-bit numerical chunks, and a flag for a set bit beyond them. Width
keeps leading zero fields intact. -/
def buffer (bits : Bits) : Nat :=
  Nat.pair (Nat.pair bits.length (if (bits.drop 28).any id then 1 else 0))
    (Nat.pair (bitsValue (bits.take 14)) (bitsValue ((bits.drop 14).take 14)))

private def position : Scalar := comp fst (comp fst snd)
private def overflow : Scalar := comp snd (comp fst snd)
private def lo : Scalar := comp fst (comp snd snd)
private def hi : Scalar := comp snd (comp snd snd)
private def after : Scalar := comp inc position

private def before (width : Nat) : Scalar := comp lessFlag (pair position (lit width))
private def shift (n : Scalar) : Scalar := comp powerOfTwo n

private def recordLow : Scalar :=
  pair (pair after overflow) (pair (add lo (shift position)) hi)
private def recordHigh : Scalar :=
  pair (pair after overflow) (pair lo (add hi (shift (sub position (lit 14)))))
private def recordOverflow : Scalar := pair (pair after (lit 1)) (pair lo hi)
private def recordZero : Scalar := pair (pair after overflow) (comp snd snd)

/-- Append at most one set bit, with arithmetic bounded in each chunk. -/
def writeBit : Scalar :=
  dispatch fst recordZero (dispatch (before 14) (dispatch (before 28) recordOverflow recordHigh) recordLow)

private theorem bits_snoc (xs : Bits) (b : Bool) :
    bitsValue (xs ++ [b]) = bitsValue xs + (if b then 2^xs.length else 0) := by
  induction xs with
  | nil => cases b <;> decide
  | cons a as ih =>
    cases a <;> cases b <;>
      simp only [List.cons_append, List.length_cons, bitsValue, ih, Bool.cond_false, Bool.cond_true,
        Bool.false_eq_true, ite_true, ite_false, Nat.pow_succ, Nat.bit, Nat.mul_add] <;> omega

private theorem take_snoc (xs : Bits) (b : Bool) (k : Nat) :
    (xs ++ [b]).take k = if xs.length < k then xs ++ [b] else xs.take k := by
  by_cases h : xs.length < k
  · rw [ite_eq_left h, List.take_of_length_le]
    simp
    omega
  · rw [ite_eq_right h, List.take_append_of_le_length (by omega)]

private theorem drop_snoc (xs : Bits) (b : Bool) (k : Nat) :
    (xs ++ [b]).drop k = if k ≤ xs.length then xs.drop k ++ [b] else [] := by
  by_cases h : k ≤ xs.length
  · rw [ite_eq_left h, List.drop_append_of_le_length h]
  · rw [ite_eq_right h, List.drop_eq_nil_iff.mpr]
    simp
    omega

private theorem write_when_low (xs : Bits) (b : Bool) (h : xs.length < 14) :
    Scalar.value writeBit (Nat.pair b.toNat (buffer xs)) = buffer (xs ++ [b]) := by
  have d14 : ¬ 14 ≤ xs.length := by omega
  have d28 : ¬ 28 ≤ xs.length := by omega
  have empty14 : xs.drop 14 = [] := List.drop_eq_nil_iff.mpr (by omega)
  have empty28 : xs.drop 28 = [] := List.drop_eq_nil_iff.mpr (by omega)
  have on14 : xs.take 14 = xs := List.take_of_length_le (by omega)
  cases b <;> simp [writeBit, before, dispatch_value, recordZero, recordLow, recordHigh,
    recordOverflow, position, lo, hi, overflow, after, buffer, comp, fst, snd, inc, lit, pair,
    lessFlag_value, add_value, sub_value, power_value, shift, take_snoc, drop_snoc, h,
    d14, d28, empty14, empty28, on14, bits_snoc]

private theorem write_when_high (xs : Bits) (b : Bool) (h14 : 14 ≤ xs.length) (h28 : xs.length < 28) :
    Scalar.value writeBit (Nat.pair b.toNat (buffer xs)) = buffer (xs ++ [b]) := by
  have d28 : ¬ 28 ≤ xs.length := by omega
  have o14 : ¬ xs.length < 14 := by omega
  have inside : xs.length - 14 < 14 := by omega
  have empty28 : xs.drop 28 = [] := List.drop_eq_nil_iff.mpr (by omega)
  have allHigh : (xs.drop 14).take 14 = xs.drop 14 := List.take_of_length_le (by rw [List.length_drop]; omega)
  cases b <;> simp [writeBit, before, dispatch_value, recordZero, recordLow, recordHigh,
    recordOverflow, position, lo, hi, overflow, after, buffer, comp, fst, snd, inc, lit, pair,
    lessFlag_value, add_value, sub_value, power_value, shift, take_snoc, drop_snoc, h14,
    h28, o14, d28, inside, allHigh, empty28, bits_snoc]

private theorem write_when_past (xs : Bits) (b : Bool) (h28 : 28 ≤ xs.length) :
    Scalar.value writeBit (Nat.pair b.toNat (buffer xs)) = buffer (xs ++ [b]) := by
  have h14 : 14 ≤ xs.length := by omega
  have o14 : ¬ xs.length < 14 := by omega
  have o28 : ¬ xs.length < 28 := by omega
  have out : ¬ xs.length - 14 < 14 := by omega
  cases b <;> simp [writeBit, before, dispatch_value, recordZero, recordLow, recordHigh,
    recordOverflow, position, lo, hi, overflow, after, buffer, comp, fst, snd, inc, lit, pair,
    lessFlag_value, add_value, sub_value, power_value, shift, take_snoc, drop_snoc, h14,
    h28, o14, o28, out]

theorem write_value (xs : Bits) (b : Bool) :
    Scalar.value writeBit (Nat.pair b.toNat (buffer xs)) = buffer (xs ++ [b]) := by
  by_cases low : xs.length < 14
  · exact write_when_low xs b low
  · by_cases high : xs.length < 28
    · exact write_when_high xs b (by omega) high
    · exact write_when_past xs b (by omega)

def encodeBuffer : Scalar := pair (comp fst fst) (comp joinChunks snd)
theorem encode_components (w flag lo hi : Nat) :
    Scalar.value encodeBuffer (Nat.pair (Nat.pair w flag) (Nat.pair lo hi)) =
      Nat.pair w (Scalar.value joinChunks (Nat.pair lo hi)) := by
  simp only [encodeBuffer, comp, pair, fst, snd, Nat.unpair_pair]

#print axioms write_value
end D5.S0.Rewriting.P4NegativeWireBuffer
