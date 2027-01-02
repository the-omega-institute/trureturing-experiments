import RawFrameExact

set_option autoImplicit false
namespace D5.S0.Rewriting.P4RawIngressLink

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKCodec (Bits encodeResult)
open TypedSKValueCodec (bitCode)
open TypedSKGoalCodec (encode field)
open Lax51Proofs.RamToTM (bitsValue)
open P4Radix.ImportWord (limit)
open P4RawFrameExact (frames)
open P4RawFrames65 (typeReader)
open private typeField contextFields rest_lt_field from D5.S0.Rewriting.TypedSKGoalCodec
open private decode_fields context_width from TypeFieldSequenceShell
open private decoded from SharedSaturationIngress
open private skipOrRun process onDecoded from NegativeIngress
open private onRequest from NegativeModelEndpoint
open private Scalar Scalar.code Scalar.correct comp comp_eval pair_eval left_eval
  from D5.S0.Rewriting.TypedSKRunCode
open private compact both from StreamingBody

def payloads (Γ : List Ty) (goal : Ty) : List Bits :=
  (goal :: Γ).map fun a => encodeResult (.accepted a)

structure Fits (Γ : List Ty) (goal : Ty) : Prop where
  width : (frames (payloads Γ goal)).length ≤ 65
  numeral : bitsValue (frames (payloads Γ goal)) < limit 6
  fieldWidth : ∀ p ∈ payloads Γ goal, p.length ≤ 16

private theorem frame_eq (Γ : List Ty) (goal : Ty) :
    encode Γ goal = bitCode (frames (payloads Γ goal)) := by
  have context (xs : List Ty) :
      contextFields xs = frames (xs.map fun a => encodeResult (.accepted a)) := by
    induction xs with
    | nil => rfl
    | cons a xs ih =>
      change typeField a (contextFields xs) =
        field (encodeResult (.accepted a)) (frames (xs.map fun a => encodeResult (.accepted a)))
      simp only [typeField, ih]
  change bitCode (typeField goal (contextFields Γ)) = _
  rw [context]
  rfl

theorem type_exact (Γ : List Ty) (goal : Ty) (ok : Fits Γ goal) :
    typeReader.eval (encode Γ goal) = Part.some (TypeFieldSequence.pack (goal :: Γ)) := by
  have framing := P4RawFrameExact.exact (payloads Γ goal) ok.width ok.numeral ok.fieldWidth
  rw [← frame_eq Γ goal] at framing
  rw [typeReader, comp_eval, pair_eval, framing, left_eval]
  simp only [Part.bind_some, Part.map_some]
  have originalWidth : (goal :: Γ).length ≤ (encode Γ goal).unpair.1 := by
    have strict := rest_lt_field (encodeResult (.accepted goal)) (contextFields Γ)
    have ctx := context_width Γ
    change Γ.length + 1 ≤ (bitCode (typeField goal (contextFields Γ))).unpair.1
    simp only [bitCode, Nat.unpair_pair, typeField]
    omega
  have pack_eq : GoalFrameSequenceFast.pack (payloads Γ goal) = GoalFrameSequenceCode.pack (payloads Γ goal) :=
    GoalFrameSequenceFast.pack_same _
  rw [pack_eq, TypeFieldSequenceShell.fields_eval _ _ (by simpa [payloads] using originalWidth)]
  rw [payloads, decode_fields]
  rfl

private def projected : Code := .pair typeReader .left

theorem same_decoder (Γ : List Ty) (a : Ty) (fit : Fits Γ a) :
    projected.eval (encode Γ a) = decoded.eval (encode Γ a) := by
  simp only [projected, decoded, pair_eval, type_exact _ _ fit, TypeFieldSequenceShell.reader_goal,
    left_eval, Part.bind_some, Part.map_some]

def endpoint (serializer : Scalar) : Code := .comp (skipOrRun serializer) (.pair .id projected)

theorem same_endpoint (serializer : Scalar) (Γ : List Ty) (a : Ty) (fit : Fits Γ a) :
    (endpoint serializer).eval (encode Γ a) = (P4NegativeIngress.endpoint serializer).eval (encode Γ a) := by
  simp only [endpoint, P4NegativeIngress.endpoint, comp_eval, pair_eval, same_decoder _ _ fit]

def narrowWire : Code := endpoint (comp compact both)

def cycleWire : Code := .comp P4CycleWire.code (.pair .id (.comp process projected))

theorem cycle_connection (Γ : List Ty) (a : Ty) (fit : Fits Γ a) :
    cycleWire.eval (encode Γ a) =
      (.comp P4CycleWire.code (.pair .id onRequest) : Code).eval (encode Γ a) := by
  simp only [cycleWire, comp_eval, pair_eval, same_decoder _ _ fit, onDecoded, Part.bind_assoc]


open TypedSKProofSearch (formulas trace)
open P4WorldIndices (mask mask_fits markedStates)
open P4StreamBridge (BodyFits)
open private captures from NegativeModelEndpoint
open private body envelope from D5.S0.Rewriting.TypedSKNegativeProofWire
open private deduplicated from WorldIndices
open private expand_canonical from ConeModel

theorem narrow_exact (Γ : List Ty) (a : Ty) (m : TypedSKCountermodel.Model)
    (fit : Fits Γ a) (found : TypedSKCountermodel.extract Γ a = some m)
    (fields : BodyFits m) (width : (body m).length ≤ 32) :
    narrowWire.eval (encode Γ a) = Part.some (TypedSKNegativeProofWire.encodeNegative Γ a m) := by
  rw [narrowWire, same_endpoint _ _ _ fit]
  exact P4StreamRequest.exact_wire Γ a m found fields width

/-- Connect the existing saturation semantics to the wide model-to-wire
program on the same original request. Bounded execution is a separate claim. -/
theorem cycle_exact (Γ : List Ty) (a : Ty) (m : TypedSKCountermodel.Model)
    (fit : Fits Γ a) (negative : TypedSKProofSearch.search Γ a = false)
    (found : TypedSKCountermodel.extract Γ a = some m)
    (four : (formulas Γ a).length = 4)
    (marksFit : markedStates (formulas Γ a) (trace Γ a) < limit 6)
    (fields : BodyFits m) (width : (body m).length ≤ 128) :
    cycleWire.eval (encode Γ a) = Part.some (TypedSKNegativeProofWire.encodeNegative Γ a m) := by
  let u := formulas Γ a
  let root := mask u Γ
  let marks := markedStates u (trace Γ a)
  have unique : u.Nodup := deduplicated _
  have model : P4ConeModel.expand u u.length root marks = m := by
    change P4ConeModel.expand (formulas Γ a) (formulas Γ a).length (mask (formulas Γ a) Γ)
      (markedStates (formulas Γ a) (trace Γ a)) = m
    rw [expand_canonical (formulas Γ a) Γ (trace Γ a) unique]
    simpa only [TypedSKCountermodel.extract, negative, Bool.false_eq_true, ite_false, Option.some.injEq] using found
  have fields' : BodyFits (P4ConeModel.expand u u.length root marks) := model ▸ fields
  have width' : (body (P4ConeModel.expand u u.length root marks)).length ≤ 128 := model ▸ width
  rw [cycle_connection _ _ fit]
  simp only [comp_eval, pair_eval, Code.eval_id, captures, Part.bind_some, Part.map_some]
  have exactModel := P4CycleWireExact.exact (encode Γ a) u root marks four (mask_fits _ _) marksFit unique
    fields' width'
  simpa only [model, u, root, marks, TypedSKNegativeProofWire.encodeNegative, envelope] using exactModel

#print axioms type_exact
#print axioms same_endpoint
#print axioms narrow_exact
#print axioms cycle_exact
end D5.S0.Rewriting.P4RawIngressLink
