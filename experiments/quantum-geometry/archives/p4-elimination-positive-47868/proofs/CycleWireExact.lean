import CycleWindowExact

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CycleWireExact

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKCodec (Bits)
open P4StreamBridge (BodyFits)
open P4Radix.ImportWord (word limit split_word trim convert_value)
open Lax51Proofs.RamToTM (bitsValue)
open private bits_concat width_bound from NegativeWireBufferExact
open private body from D5.S0.Rewriting.TypedSKNegativeProofWire
open private limbs length from CycleWire
open private Scalar Scalar.code Scalar.value Scalar.correct comp pair fst snd comp_eval
  from D5.S0.Rewriting.TypedSKRunCode

private theorem splitValue (xs : Bits) (k : Nat) :
    bitsValue (xs.take k) = bitsValue xs % 2^k ∧
      bitsValue (xs.drop k) = bitsValue xs / 2^k := by
  by_cases short : xs.length ≤ k
  · have small := (width_bound xs).trans_le (Nat.pow_le_pow_right (by decide : 0 < 2) short)
    simp [List.take_of_length_le short, List.drop_eq_nil_iff.mpr short,
      Nat.mod_eq_of_lt small, Nat.div_eq_of_lt small, bitsValue]
  · have len : (xs.take k).length = k := by simp [List.length_take, Nat.min_eq_left (by omega : k ≤ xs.length)]
    have split := bits_concat (xs.take k) (xs.drop k)
    rw [List.take_append_drop, len] at split
    have lower : bitsValue (xs.take k) < 2^k := by simpa only [len] using width_bound (xs.take k)
    constructor
    · conv_rhs => rw [split, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt lower]
    · conv_rhs =>
        rw [split, Nat.add_mul_div_left _ _ (Nat.two_pow_pos _), Nat.div_eq_of_lt lower, Nat.zero_add]

private theorem limbExact (d position : Nat) (obs : Nat) (bs : Bits)
    (windows : ∀ i, Scalar.value (P4CycleWindow.atOffset i) obs = P4StreamWindow.buffer i bs) :
    Scalar.value (limbs d position) obs = word (4+d) (bitsValue (bs.drop position)) := by
  induction d generalizing position with
  | zero =>
    have low := (splitValue (bs.drop position) 16).1
    have fit : bitsValue ((bs.drop position).take 16) < limit 4 := by
      rw [low]
      exact Nat.mod_lt _ (Nat.two_pow_pos _)
    simp only [limbs, comp, snd, windows, P4StreamWindow.buffer, P4StreamWindow.width, Nat.unpair_pair]
    rw [convert_value _ _ fit, low]
    exact trim 4 _
  | succ d ih =>
    have size : 2^(4+d) = 16*2^d := by rw [pow_add]; rfl
    have same : 4+(d+1) = 4+d+1 := by omega
    simp only [limbs, pair, ih, same, split_word]
    congr 1
    have dropEq : (bs.drop position).drop (16*2^d) = bs.drop (position + 16*2^d) := by
      simp [List.drop_drop]
    rw [← dropEq, (splitValue (bs.drop position) (16*2^d)).2, limit, size]

/-- Full original P3 wire from the original prepared formula table and mark
bitmap. The domain includes the observed four-world cyclic request. -/
theorem exact (raw : Nat) (u : List Ty) (root marks : Nat)
    (four : u.length = 4) (rootBound : root < 2^u.length) (marksBound : marks < limit 6)
    (unique : u.Nodup) (fits : BodyFits (P4ConeModel.expand u u.length root marks))
    (bodyFit : (body (P4ConeModel.expand u u.length root marks)).length ≤ 128) :
    P4CycleWire.code.eval
      (Nat.pair raw (Nat.pair (TypeFieldSequence.pack u) (P4ModelObservation.packet u.length root marks))) =
      Part.some (Nat.pair raw (Nat.pair 1 (TypedSKValueCodec.bitCode (body (P4ConeModel.expand u u.length root marks))))) := by
  let bs := body (P4ConeModel.expand u u.length root marks)
  let obs := Nat.pair (TypeFieldSequence.pack u) (P4ModelObservation.packet u.length root marks)
  have win : ∀ i, Scalar.value (P4CycleWindow.atOffset i) obs = P4StreamWindow.buffer i bs :=
    by
      intro i
      dsimp only [obs, bs]
      exact P4CycleWindowExact.exact u root marks i four rootBound marksBound unique fits
  change P4CycleWire.code.eval (Nat.pair raw obs) = _
  have layout : Scalar.value (pair fst (pair (comp length snd) (comp (limbs 3 0) snd))) (Nat.pair raw obs) =
      P4WideFrame.framedInput 7 raw bs := by
    simp only [pair, comp, fst, snd, Nat.unpair_pair, length, win, P4StreamWindow.buffer,
      limbExact 3 0 _ _ win, List.drop_zero, P4WideFrame.framedInput]
  rw [P4CycleWire.code, comp_eval, Scalar.correct, layout, Part.bind_some, P4WideFrame.framed_exact 7 raw bs bodyFit]

#print axioms exact
end D5.S0.Rewriting.P4CycleWireExact
