import StreamRows

set_option autoImplicit false
namespace D5.S0.Rewriting.P4StreamWindow

open TypedSKCodec (Bits)
open Lax51Proofs.RamToTM (bitsValue)
open private bits_snoc drop_snoc take_snoc from NegativeWireBuffer
open private Scalar Scalar.value
  arg lit inc fst snd comp pair dispatch dispatch_value add add_value sub sub_value
  repeatStep divide divide_value from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode
open private powerOfTwo power_value from BitmapRoundCode

def width : Nat := 16
def buffer (offset : Nat) (bits : Bits) : Nat :=
  Nat.pair offset (Nat.pair bits.length (bitsValue ((bits.drop offset).take width)))

private def off : Scalar := comp fst snd
private def cursor : Scalar := comp fst (comp snd snd)
private def limb : Scalar := comp snd (comp snd snd)
private def delta : Scalar := sub cursor off
private def next (data : Scalar) : Scalar := pair off (pair (comp inc cursor) data)
private def below : Scalar := comp lessFlag (pair cursor off)
private def within : Scalar := comp lessFlag (pair delta (lit width))
private def setBit : Scalar := next (add limb (comp powerOfTwo delta))

/-- Set the next bit in the selected window. The cursor counts the whole stream. -/
def writeBit : Scalar :=
  dispatch fst (next limb)
    (dispatch below (dispatch within (next limb) setBit) (next limb))

theorem write_value (o : Nat) (xs : Bits) (b : Bool) :
    Scalar.value writeBit (Nat.pair b.toNat (buffer o xs)) = buffer o (xs ++ [b]) := by
  by_cases low : xs.length < o
  · have notLow : ¬ o ≤ xs.length := by omega
    have empty : xs.drop o = [] := List.drop_eq_nil_iff.mpr (by omega)
    cases b <;> simp [writeBit, dispatch_value, below, within, setBit, cursor, limb, off, delta,
      next, comp, pair, fst, snd, inc, lit, buffer, lessFlag_value, sub_value, drop_snoc,
      low, notLow, empty]
  · have enough : o ≤ xs.length := by omega
    by_cases fits : (xs.drop o).length < width
    · have all : (xs.drop o).take width = xs.drop o := List.take_of_length_le (by omega)
      rw [List.length_drop] at fits
      cases b <;> simp [writeBit, dispatch_value, below, within, setBit, cursor, limb, off, delta,
        next, comp, pair, fst, snd, inc, lit, buffer, lessFlag_value, sub_value, drop_snoc,
        low, enough, take_snoc, List.length_drop, fits, all, bits_snoc, add_value, power_value]
    · have notFits : ¬ xs.length - o < width := by simpa using fits
      cases b <;> simp [writeBit, dispatch_value, below, within, setBit, cursor, limb, off, delta,
        next, comp, pair, fst, snd, inc, lit, buffer, lessFlag_value, sub_value, drop_snoc,
        low, enough, take_snoc, List.length_drop, notFits]

private def digit : Scalar := comp snd (comp (divide 2) fst)
private def half : Scalar := comp fst (comp (divide 2) fst)
private def bitOne : Scalar := comp writeBit (pair (lit 1) snd)
private def bitStep : Scalar := dispatch fst arg
  (pair half (comp writeBit (pair digit bitOne)))

open private payloadBits field_shape from NegativeWireFields

private theorem bit_step_zero (o : Nat) (xs : Bits) :
    Scalar.value bitStep (Nat.pair 0 (buffer o xs)) = Nat.pair 0 (buffer o xs) := by
  simp [bitStep, dispatch_value, fst, arg]

private theorem bit_step_cons (o n : Nat) (b : Bool) (nonzero : n = 0 → b = true) (xs : Bits) :
    Scalar.value bitStep (Nat.pair (Nat.bit b n) (buffer o xs)) =
      Nat.pair n (buffer o (xs ++ [true,b])) := by
  have nz : Nat.bit b n ≠ 0 := by
    intro zero
    have bits := Nat.bits_append_bit n b nonzero
    rw [zero] at bits
    simp at bits
  simp only [bitStep, dispatch_value, fst, snd, Nat.unpair_pair, nz, ite_false, pair, half, comp,
    digit, bitOne, divide_value 2 rfl, Nat.bit_div_two, Nat.bit_mod_two, lit]
  have yes := write_value o xs true
  change Scalar.value writeBit (Nat.pair 1 (buffer o xs)) = buffer o (xs ++ [true]) at yes
  rw [yes]
  simpa only [List.append_assoc, List.cons_append, List.nil_append] using
    congrArg (Nat.pair n) (write_value o (xs ++ [true]) b)

private theorem fields_iter (o n ticks : Nat) (xs : Bits) (fits : n.bits.length ≤ ticks) :
    ((Scalar.value bitStep)^[ticks]) (Nat.pair n (buffer o xs)) =
      Nat.pair 0 (buffer o (xs ++ payloadBits n.bits)) := by
  induction n using Nat.binaryRec' generalizing ticks xs with
  | zero =>
    rw [Function.iterate_fixed (bit_step_zero o xs)]
    simp [payloadBits]
  | bit b n nonzero ih =>
    have shape := Nat.bits_append_bit n b nonzero
    cases ticks with
    | zero => simp [shape] at fits
    | succ ticks =>
      have tailFits : n.bits.length ≤ ticks := by simpa only [shape, List.length_cons, Nat.succ_le_succ_iff] using fits
      rw [Function.iterate_succ_apply, bit_step_cons _ _ _ nonzero, ih _ _ tailFits, shape]
      simp [payloadBits, List.append_assoc]

def fieldLimit : Nat := 14

-- The caller checks field size. The object writes the original delimiter and data order.
def appendField : Scalar := comp writeBit (pair (lit 0)
  (comp snd (comp (repeatStep bitStep) (pair arg (lit fieldLimit)))))

open private putNat from D5.S0.Rewriting.TypedSKNegativeProofWire

theorem append_field (o n : Nat) (xs : Bits) (fits : n.bits.length ≤ fieldLimit) :
    Scalar.value appendField (Nat.pair n (buffer o xs)) =
      buffer o (xs ++ putNat n []) := by
  simp only [appendField, comp, repeatStep, pair, arg, id_eq, lit, Nat.unpair_pair]
  rw [fields_iter _ _ _ _ fits]
  simp only [snd, Nat.unpair_pair]
  have stop := write_value o (xs ++ payloadBits n.bits) false
  change Scalar.value writeBit (Nat.pair 0 (buffer o (xs ++ payloadBits n.bits))) = _ at stop
  rw [stop, putNat, field_shape, List.append_assoc]

#print axioms write_value
#print axioms append_field
end D5.S0.Rewriting.P4StreamWindow
