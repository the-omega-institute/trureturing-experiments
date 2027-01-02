import NegativeWireBuffer

set_option autoImplicit false
namespace D5.S0.Rewriting.P4NegativeWireFields

open Nat.Partrec (Code)
open TypedSKCodec (Bits)
open P4NegativeWireBuffer (buffer writeBit write_value)
open private Scalar Scalar.code Scalar.value Scalar.correct
  arg lit fst snd comp pair dispatch dispatch_value repeatStep divide divide_value
  from D5.S0.Rewriting.TypedSKRunCode

private def digit : Scalar := comp snd (comp (divide 2) fst)
private def half : Scalar := comp fst (comp (divide 2) fst)
private def bitOne : Scalar := comp writeBit (pair (lit 1) snd)
private def bitStep : Scalar := dispatch fst arg
  (pair half (comp writeBit (pair digit bitOne)))

private def payloadBits : Bits → Bits
  | [] => []
  | d :: ds => true :: d :: payloadBits ds

private theorem bit_step_zero (xs : Bits) :
    Scalar.value bitStep (Nat.pair 0 (buffer xs)) = Nat.pair 0 (buffer xs) := by
  simp [bitStep, dispatch_value, fst, arg]

private theorem bit_step_cons (n : Nat) (b : Bool) (nonzero : n = 0 → b = true) (xs : Bits) :
    Scalar.value bitStep (Nat.pair (Nat.bit b n) (buffer xs)) =
      Nat.pair n (buffer (xs ++ [true,b])) := by
  have nz : Nat.bit b n ≠ 0 := by
    intro zero
    have bits := Nat.bits_append_bit n b nonzero
    rw [zero] at bits
    simp at bits
  simp only [bitStep, dispatch_value, fst, snd, Nat.unpair_pair, nz, ite_false, pair, half, comp,
    digit, bitOne, divide_value 2 rfl, Nat.bit_div_two, Nat.bit_mod_two, lit]
  have yes := write_value xs true
  change Scalar.value writeBit (Nat.pair 1 (buffer xs)) = buffer (xs ++ [true]) at yes
  rw [yes]
  cases b
  · have no := write_value (xs ++ [true]) false
    change Scalar.value writeBit (Nat.pair 0 (buffer (xs ++ [true]))) = _ at no
    simpa only [Bool.toNat_false, List.append_assoc, List.cons_append, List.nil_append] using congrArg (Nat.pair n) no
  · have last := write_value (xs ++ [true]) true
    change Scalar.value writeBit (Nat.pair 1 (buffer (xs ++ [true]))) = _ at last
    simpa only [Bool.toNat_true, List.append_assoc, List.cons_append, List.nil_append] using congrArg (Nat.pair n) last

private theorem fields_iter (n ticks : Nat) (xs : Bits) (fits : n.bits.length ≤ ticks) :
    ((Scalar.value bitStep)^[ticks]) (Nat.pair n (buffer xs)) =
      Nat.pair 0 (buffer (xs ++ payloadBits n.bits)) := by
  induction n using Nat.binaryRec' generalizing ticks xs with
  | zero =>
    rw [Function.iterate_fixed (bit_step_zero xs)]
    simp [payloadBits]
  | bit b n nonzero ih =>
    have shape := Nat.bits_append_bit n b nonzero
    cases ticks with
    | zero => simp [shape] at fits
    | succ ticks =>
      have tailFits : n.bits.length ≤ ticks := by
        simp only [shape, List.length_cons, Nat.succ_le_succ_iff] at fits
        exact fits
      rw [Function.iterate_succ_apply, bit_step_cons _ _ nonzero, ih _ _ tailFits, shape]
      simp [payloadBits, List.append_assoc]

private def poison : Scalar := pair (pair (comp fst fst) (lit 1)) snd
private def endField : Scalar :=
  dispatch fst (comp writeBit (pair (lit 0) snd)) (comp poison snd)

def fieldLimit : Nat := 14

/-- Encode the actual schema field, with at most fieldLimit significant bits
per number. Larger fields set the overflow flag rather than being truncated. -/
def appendField : Scalar := comp endField (comp (repeatStep bitStep) (pair arg (lit fieldLimit)))

private theorem field_shape (payload suffix : Bits) :
    TypedSKGoalCodec.field payload suffix = payloadBits payload ++ false :: suffix := by
  induction payload with
  | nil => rfl
  | cons b bs ih => simp [TypedSKGoalCodec.field, payloadBits, ih]

theorem append_field (n : Nat) (xs : Bits) (fits : n.bits.length ≤ fieldLimit) :
    Scalar.value appendField (Nat.pair n (buffer xs)) =
      buffer (xs ++ TypedSKGoalCodec.field n.bits []) := by
  simp only [appendField, comp, repeatStep, pair, arg, id_eq, lit, Nat.unpair_pair]
  rw [fields_iter _ _ _ fits]
  simp only [endField, dispatch_value, fst, snd, Nat.unpair_pair, ite_true, comp, pair, lit]
  have stop := write_value (xs ++ payloadBits n.bits) false
  change Scalar.value writeBit (Nat.pair 0 (buffer (xs ++ payloadBits n.bits))) = _ at stop
  rw [stop, field_shape]
  simp only [List.append_assoc]

#print axioms append_field
end D5.S0.Rewriting.P4NegativeWireFields
