import NegativeWireBuffer

set_option autoImplicit false
set_option maxHeartbeats 50000
namespace D5.S0.Rewriting.P4NegativeWireBuffer
open Lax51Proofs.RamToTM (bitsValue)
open TypedSKCodec (Bits)
open P4NegativeWireJoin (chunkBits radix joinChunks join_value)
open private Scalar Scalar.value comp pair fst snd from D5.S0.Rewriting.TypedSKRunCode
private theorem bits_concat (a b : Bits) :
    bitsValue (a ++ b) = bitsValue a + 2 ^ a.length * bitsValue b := by
  induction a with
  | nil => simp [bitsValue]
  | cons head tail ih =>
    simp only [List.cons_append, List.length_cons, bitsValue, ih, Nat.pow_succ]
    rw [Nat.mul_comm (2^tail.length) 2]
    cases head <;> simp only [Nat.mul_assoc, Nat.bit, Nat.mul_add,
      Bool.cond_true, Bool.cond_false, Nat.add_right_comm]

private theorem width_bound (xs : Bits) : bitsValue xs < 2 ^ xs.length := by
  induction xs with
  | nil => decide
  | cons b xs ih =>
    cases b <;> simp only [List.length_cons, Nat.pow_succ, bitsValue, Nat.bit,
      Bool.cond_false, Bool.cond_true] <;> omega


private theorem noOnes (xs : Bits) (empty : xs.any id = false) : bitsValue xs = 0 := by
  induction xs with
  | nil => rfl
  | cons b rest ih =>
    cases b
    · have sub : rest.any id = false := by simpa using empty
      simp [bitsValue, Nat.bit, ih sub]
    · simp at empty

private theorem splitValue (xs : Bits) (empty : (xs.drop 28).any id = false) :
    bitsValue xs = bitsValue (xs.take 14) +
      (2 : Nat)^14 * bitsValue ((xs.drop 14).take 14) := by
  by_cases short : xs.length < 14
  · have low : xs.take 14 = xs := List.take_of_length_le (Nat.le_of_lt short)
    have high : xs.drop 14 = [] := List.drop_eq_nil_iff.mpr (Nat.le_of_lt short)
    simp only [low, high, List.take_nil, bitsValue, Nat.mul_zero, Nat.add_zero]
  · have lowPart := bits_concat (xs.take 14) (xs.drop 14)
    rw [List.take_append_drop] at lowPart
    have highPart := bits_concat ((xs.drop 14).take 14) ((xs.drop 14).drop 14)
    rw [List.take_append_drop, List.drop_drop, noOnes (xs.drop 28) empty,
      Nat.mul_zero, Nat.add_zero] at highPart
    have lowLen : (xs.take 14).length = 14 := by
      rw [List.length_take, Nat.min_eq_left (Nat.le_of_not_gt short)]
    exact lowPart.trans (congrArg₂ (· + ·) rfl (congrArg₂ (· * ·) (congrArg ((2 : Nat)^·) lowLen) highPart))

theorem numeric_fits (xs : Bits) (h : (xs.drop 28).any id = false) :
    Scalar.value joinChunks
      (Nat.pair (bitsValue (xs.take 14)) (bitsValue ((xs.drop 14).take 14))) = bitsValue xs := by
  have hiLength : ((xs.drop 14).take 14).length ≤ 14 := by
    rw [List.length_take]
    exact Nat.min_le_left _ _
  have hp : (2 : Nat)^((xs.drop 14).take 14).length ≤ 2^14 :=
    Nat.pow_le_pow_right (show (0 : Nat) < 2 from Nat.succ_pos 1) hiLength
  have highFit : bitsValue ((xs.drop 14).take 14) < radix :=
    lt_of_lt_of_le (width_bound ((xs.drop 14).take 14)) hp
  exact (join_value _ _ highFit).trans (splitValue xs h).symm

theorem encode_value (xs : Bits) (h : (xs.drop 28).any id = false) :
    Scalar.value encodeBuffer (buffer xs) = TypedSKValueCodec.bitCode xs := by
  rw [buffer, encode_components, numeric_fits _ h]
  rfl

#print axioms encode_value
end D5.S0.Rewriting.P4NegativeWireBuffer
