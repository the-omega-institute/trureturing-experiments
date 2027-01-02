import StreamBridge

set_option autoImplicit false
namespace D5.S0.Rewriting.P4StreamRequest

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKCodec (Bits)
open TypedSKProofSearch (formulas trace search)
open TypedSKGoalCodec (encode)
open P4WorldIndices (mask mask_fits markedStates)
open P4StreamWindow (buffer)
open P4StreamingBody (atOffset)
open P4StreamBridge (BodyFits window_model)
open Lax51Proofs.RamToTM (bitsValue)
open private onNegative onRequest captures emitFields from NegativeModelEndpoint
open private rootFlag markAddress from ModelObservation
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd comp pair
  comp_eval pair_eval dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private multiply bit_value from BitmapRoundCode
open private deduplicated from WorldIndices
open private expand_canonical from ConeModel
open private body from D5.S0.Rewriting.TypedSKNegativeProofWire

private theorem endpoint_exact (writer : Scalar) (Γ : List Ty) (a : Ty)
    (result : TypedSKCountermodel.Model → Nat)
    (fits : ∀ m, TypedSKCountermodel.extract Γ a = some m →
      Scalar.value writer (Nat.pair (TypeFieldSequence.pack (formulas Γ a))
        (P4ModelObservation.packet (formulas Γ a).length (mask (formulas Γ a) Γ)
          (markedStates (formulas Γ a) (trace Γ a)))) = result m) :
    (P4NegativeIngress.endpoint writer).eval (encode Γ a) =
      Part.some ((TypedSKCountermodel.extract Γ a).elim 0
        (fun m => Nat.pair (encode Γ a) (Nat.pair 1 (result m)))) := by
  rw [P4NegativeIngress.valid_endpoint]
  have rootBit := P4CompactSaturation.original_decision Γ a
  simp only [P4CompactSaturation.decision, P4CompactSaturation.original_bitmap,
    P4RootAddress.root_exact, P4RootAddress.goal_index, Nat.add_zero, pair_eval, comp_eval,
    Part.bind_some, Part.map_some, Scalar.correct, bit_value, Part.some_inj] at rootBit
  simp only [comp_eval, pair_eval, Code.eval_id, captures, Part.bind_some,
    Part.map_some, Scalar.correct, onNegative, dispatch_value, emitFields, comp, pair, fst, snd,
    Nat.unpair_pair, rootFlag, markAddress, lit]
  change Part.some (if Scalar.value _ _ = 0 then _ else _) = _
  simp only [P4ModelObservation.packet, Nat.unpair_pair, multiply, bit_value, rootBit]
  cases accepts : search Γ a
  · let model := P4ConeModel.expand (formulas Γ a) (formulas Γ a).length (mask (formulas Γ a) Γ)
      (markedStates (formulas Γ a) (trace Γ a))
    have extract : TypedSKCountermodel.extract Γ a = some model := by
      simp only [model, expand_canonical (formulas Γ a) Γ (trace Γ a) (deduplicated _),
        TypedSKCountermodel.extract, accepts, Bool.false_eq_true, ite_false]
    simp only [extract, Option.elim_some, Bool.false_eq_true, ite_false, ite_true]
    simpa only [P4ModelObservation.packet] using congrArg
      (fun n => Part.some (Nat.pair (encode Γ a) (Nat.pair 1 n))) (fits model extract)
  · simp [TypedSKCountermodel.extract, accepts]

private theorem at_offset_value (Γ : List Ty) (a : Ty) (m : TypedSKCountermodel.Model)
    (offset : Nat) (ex : TypedSKCountermodel.extract Γ a = some m) (fits : BodyFits m) :
    Scalar.value (atOffset offset) (Nat.pair (TypeFieldSequence.pack (formulas Γ a))
      (P4ModelObservation.packet (formulas Γ a).length (mask (formulas Γ a) Γ)
        (markedStates (formulas Γ a) (trace Γ a)))) = buffer offset (body m) := by
  have negative : search Γ a = false := by
    cases h : search Γ a
    · rfl
    · simp [TypedSKCountermodel.extract, h] at ex
  have equality : P4ConeModel.expand (formulas Γ a) (formulas Γ a).length (mask (formulas Γ a) Γ)
      (markedStates (formulas Γ a) (trace Γ a)) = m := by
    rw [expand_canonical (formulas Γ a) Γ (trace Γ a) (deduplicated _)]
    simpa only [TypedSKCountermodel.extract, negative, Bool.false_eq_true, ite_false, Option.some.injEq] using ex
  have holds := window_model (formulas Γ a) (mask (formulas Γ a) Γ)
    (markedStates (formulas Γ a) (trace Γ a)) offset (mask_fits _ _) (deduplicated _)
    (equality ▸ fits)
  simpa only [atOffset, comp, pair, arg, id_eq, lit, equality] using holds

/-- For all requests and offsets, the original endpoint binds the actual P3
delimiter window to the original request. This is a semantic eval theorem. -/
theorem request_window (Γ : List Ty) (a : Ty) (offset : Nat)
    (fits : ∀ m, TypedSKCountermodel.extract Γ a = some m → BodyFits m) :
    (P4StreamingBody.windowCode offset).eval (encode Γ a) =
      Part.some ((TypedSKCountermodel.extract Γ a).elim 0
        (fun m => Nat.pair (encode Γ a) (Nat.pair 1 (buffer offset (body m))))) :=
  endpoint_exact _ Γ a _ (fun m ex => at_offset_value Γ a m offset ex (fits m ex))


open private compact both join limb len noMoreThan32 from StreamingBody
open private lessFlag lessFlag_value from PairBoundaryCode
open private bits_concat width_bound from NegativeWireBufferExact

private theorem joined (xs : Bits) (short : xs.length ≤ 32) :
    Scalar.value compact (Nat.pair (buffer 0 xs) (buffer 16 xs)) =
      TypedSKValueCodec.bitCode xs := by
  have shorter : xs.length < 33 := by omega
  have hiBound : (xs.drop 16).length ≤ 16 := by
    rw [List.length_drop]
    omega
  have hiAll : (xs.drop 16).take 16 = xs.drop 16 := List.take_of_length_le hiBound
  have fit : bitsValue (xs.drop 16) < P4StreamJoin.radix :=
    lt_of_lt_of_le (width_bound _) (Nat.pow_le_pow_right (by decide) hiBound)
  simp only [compact, noMoreThan32, dispatch_value, join, len, limb, comp, pair, fst, snd, lit,
    Nat.unpair_pair, lessFlag_value, shorter, ite_true, Nat.one_ne_zero, ite_false,
    buffer, P4StreamWindow.width, List.drop_zero, hiAll, P4StreamJoin.join_value _ _ fit, P4StreamJoin.radix,
    P4StreamJoin.chunkBits, TypedSKValueCodec.bitCode]
  apply congrArg (Nat.pair xs.length)
  by_cases n : xs.length ≤ 16
  · rw [List.take_of_length_le n, List.drop_eq_nil_iff.mpr n]
    simp [bitsValue]
  · have split := bits_concat (xs.take 16) (xs.drop 16)
    rw [List.take_append_drop, List.length_take, Nat.min_eq_left (by omega)] at split
    exact split.symm

/-- The exact canonical wire is produced for any negative request whose
individual fields fit and whose body fits in two windows. -/
theorem exact_wire (Γ : List Ty) (a : Ty) (m : TypedSKCountermodel.Model)
    (ex : TypedSKCountermodel.extract Γ a = some m)
    (fields : BodyFits m) (short : (body m).length ≤ 32) :
    P4StreamingBody.wire.eval (encode Γ a) = Part.some (TypedSKNegativeProofWire.encodeNegative Γ a m) := by
  unfold P4StreamingBody.wire
  rw [endpoint_exact _ Γ a (fun m => TypedSKValueCodec.bitCode (body m))]
  · simp only [ex, Option.elim_some]
    rfl
  · intro k same
    rw [ex, Option.some.injEq] at same
    subst k
    simp only [comp, both, pair, at_offset_value _ _ _ 0 ex fields, at_offset_value _ _ _ 16 ex fields]
    exact joined _ short

#print axioms request_window
#print axioms exact_wire
end D5.S0.Rewriting.P4StreamRequest
