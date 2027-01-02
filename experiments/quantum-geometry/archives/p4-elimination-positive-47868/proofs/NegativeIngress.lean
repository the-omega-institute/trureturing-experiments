import NegativeModelEndpoint

set_option autoImplicit false
namespace D5.S0.Rewriting.P4NegativeIngress

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKCodec (Bits encodeResult decodeResult)
open TypedSKGoalCodec (encode decode decode_exact)
open TypedSKValueCodec (bitCode bitDecode bitDecode_exact)
open private field typeField contextFields rest_lt_field from D5.S0.Rewriting.TypedSKGoalCodec
open private readFields readFields_exact from GoalFrameSequenceFast
open private parse from TypeFieldSequenceShell
open private decoded shared from SharedSaturationIngress
open private withFormulas measure from RootAddress
open private countData prepared packed from ModelObservation
open private onRequest capture tableAndObservation onNegative from NegativeModelEndpoint
open private Scalar Scalar.code Scalar.value Scalar.correct
  arg lit fst snd comp positive
  comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode

private theorem frame_width (xs : List Bits) :
    xs.length ≤ (GoalFrameSequenceFast.frames xs).length := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    change xs.length + 1 ≤ (field x (GoalFrameSequenceFast.frames xs)).length
    have := rest_lt_field x (GoalFrameSequenceFast.frames xs)
    omega

private theorem parse_all (fields : List Bits) (u : List Ty)
    (classified : fields.mapM parse = some u) :
    fields = u.map (fun a => encodeResult (.accepted a)) := by
  induction fields generalizing u with
  | nil =>
    have empty : u = [] := by simpa [List.mapM_nil, pure] using classified.symm
    subst u
    rfl
  | cons bits fields ih =>
    simp only [List.mapM_cons, bind, Option.bind_eq_some_iff, pure] at classified
    obtain ⟨a, ha, tail, ht, equal⟩ := classified
    have same : a :: tail = u := Option.some.inj equal
    subst u
    have encoded : bits = encodeResult (.accepted a) := by
      apply (TypedSKCodec.decodeResult_exact _ _).mp
      unfold parse at ha
      cases h : decodeResult bits with
      | none => simp [h] at ha
      | some result => cases result <;> simp_all
    exact congrArg₂ List.cons encoded (ih tail ht)

private theorem frame_original (Γ : List Ty) (a : Ty) :
    GoalFrameSequenceFast.frames ((a :: Γ).map (fun x => encodeResult (.accepted x))) =
      typeField a (contextFields Γ) := by
  have ctx : ∀ xs : List Ty,
      GoalFrameSequenceFast.frames (xs.map (fun x => encodeResult (.accepted x))) =
        contextFields xs := by
    intro xs
    induction xs with
    | nil => rfl
    | cons x xs ih =>
      change field (encodeResult (.accepted x))
        (GoalFrameSequenceFast.frames (xs.map (fun y => encodeResult (.accepted y)))) =
          typeField x (contextFields xs)
      rw [ih]
      rfl
  rw [ctx]
  rfl

/-- The already-shared numerical field reader rejects every input outside the exact
original request language, including syntactically invalid result/type fields. -/
theorem reader_malformed (raw : Nat) (bad : decode raw = none) :
    TypeFieldSequenceShell.reader.eval raw = Part.some 0 := by
  simp only [TypeFieldSequenceShell.reader, comp_eval, pair_eval, GoalFrameSequenceFast.reader_eval,
    left_eval, Part.bind_some, Part.map_some]
  cases hb : bitDecode raw with
  | none =>
    change TypeFieldSequenceShell.fields.eval (Nat.pair (GoalFrameSequenceCode.pack []) raw.unpair.1) = _
    exact TypeFieldSequenceShell.fields_eval [] _ (Nat.zero_le _)
  | some bits =>
    have rawEq := (bitDecode_exact _ _).mp hb
    have lengthEq : raw.unpair.1 = bits.length := by rw [rawEq]; simp [bitCode]
    simp only [Option.bind_some, lengthEq]
    cases hf : readFields bits.length bits with
    | none =>
      change TypeFieldSequenceShell.fields.eval (Nat.pair (GoalFrameSequenceCode.pack []) bits.length) = _
      exact TypeFieldSequenceShell.fields_eval [] _ (Nat.zero_le _)
    | some fields =>
      have frame := (readFields_exact _ _ _ (Nat.le_refl _)).mp hf
      have bound := frame ▸ frame_width fields
      change TypeFieldSequenceShell.fields.eval (Nat.pair (GoalFrameSequenceCode.pack fields) bits.length) = _
      rw [TypeFieldSequenceShell.fields_eval _ _ bound]
      cases h : fields.mapM parse with
      | none => rfl
      | some tys =>
        cases tys with
        | nil => rfl
        | cons a Γ =>
          have encodes : raw = encode Γ a := by
            rw [rawEq, frame, parse_all fields (a :: Γ) h, frame_original]
            rfl
          rw [(decode_exact _ _ _).mpr encodes] at bad
          contradiction

private def counts : Code := .pair (.comp (Scalar.code countData) (measure : Code)) .left
private def process : Code :=
  .comp (Scalar.code tableAndObservation) (.comp (.pair .right packed) (.comp counts withFormulas))

private theorem onDecoded (raw : Nat) :
    onRequest.eval raw = (.comp process decoded : Code).eval raw := by
  simp only [onRequest, capture, prepared, shared, process, counts, comp_eval, Part.bind_assoc]

-- Input contains the retained original request and parsed fields.
-- Zero fields take the primitive-recursion base. Success processes that same parse.
private def finish (serializer : Scalar) : Code :=
  .comp (Scalar.code (onNegative serializer)) (.pair .left (.comp process .right))

private def fieldFlag : Scalar := comp positive (comp fst snd)
private def skipOrRun (serializer : Scalar) : Code :=
  .comp (.prec .zero (.comp (finish serializer) .left))
    (.pair .id (Scalar.code fieldFlag))

private theorem field_flag (raw width fields : Nat) :
    (Scalar.code fieldFlag).eval (Nat.pair raw (Nat.pair fields width)) =
      Part.some (if fields = 0 then 0 else 1) := by
  rw [Scalar.correct]
  simp [fieldFlag, positive, comp, fst, snd]

private theorem if_empty (serializer : Scalar) (raw width : Nat) :
    (skipOrRun serializer).eval (Nat.pair raw (Nat.pair 0 width)) = Part.some 0 := by
  simp only [skipOrRun, comp_eval, pair_eval, Code.eval_id, field_flag, ite_true, Part.bind_some, Part.map_some, Code.eval_prec_zero]
  rfl

private theorem if_nonempty (serializer : Scalar) (raw width fields : Nat) (valid : fields ≠ 0) :
    (skipOrRun serializer).eval (Nat.pair raw (Nat.pair fields width)) =
      (finish serializer).eval (Nat.pair raw (Nat.pair fields width)) := by
  simp only [skipOrRun, comp_eval, pair_eval, Code.eval_id, field_flag, valid, ite_false,
    Part.bind_some, Part.map_some]
  rw [show 1 = 0 + 1 by rfl, Code.eval_prec_succ, Code.eval_prec_zero]
  simp [comp_eval, left_eval, Part.bind_eq_bind]

def endpoint (serializer : Scalar) : Code := .comp (skipOrRun serializer) (.pair .id decoded)

theorem rejected (serializer : Scalar) (raw : Nat) (bad : decode raw = none) :
    (endpoint serializer).eval raw = Part.some 0 := by
  simp only [endpoint, decoded, comp_eval, pair_eval, Code.eval_id, reader_malformed raw bad,
    left_eval, Part.bind_some, Part.map_some, if_empty]

theorem valid_endpoint (serializer : Scalar) (Γ : List Ty) (a : Ty) :
    (endpoint serializer).eval (encode Γ a) =
      (.comp (Scalar.code (onNegative serializer)) (.pair .id onRequest) : Code).eval (encode Γ a) := by
  let raw := encode Γ a
  have parseEq : decoded.eval raw = Part.some (Nat.pair (TypeFieldSequence.pack (a :: Γ)) raw.unpair.1) := by
    simp only [decoded, raw, pair_eval, TypeFieldSequenceShell.reader_goal, left_eval,
      Part.bind_some, Part.map_some]
  have actual := onDecoded raw
  simp only [comp_eval, parseEq, Part.bind_some] at actual
  change (endpoint serializer).eval raw = _
  simp only [endpoint, comp_eval, pair_eval, Code.eval_id, parseEq, Part.bind_some, Part.map_some,
    if_nonempty _ _ _ _ (TypeFieldSequence.pack_nonempty a Γ), finish, left_eval, right_eval,
    Nat.unpair_pair]
  change ((process.eval _).map (Nat.pair raw)).bind _ = ((onRequest.eval raw).map (Nat.pair raw)).bind _
  rw [actual]

def certificate : Code := endpoint P4NegativeModelEndpoint.modelPayload

theorem request_exact (Γ : List Ty) (a : Ty) :
    certificate.eval (encode Γ a) =
      Part.some ((TypedSKCountermodel.extract Γ a).elim 0 (fun model =>
        Nat.pair (encode Γ a) (Nat.pair 1 (P4NegativeModelEndpoint.payload model)))) :=
  (valid_endpoint _ Γ a).trans (P4NegativeModelEndpoint.request_exact Γ a)

theorem malformed (raw : Nat) (bad : decode raw = none) :
    certificate.eval raw = Part.some 0 := rejected _ raw bad

#print axioms reader_malformed
#print axioms request_exact
#print axioms malformed
end D5.S0.Rewriting.P4NegativeIngress
