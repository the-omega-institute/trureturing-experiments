import NegativeRowsCode

set_option autoImplicit false
namespace D5.S0.Rewriting.P4NegativeModelEndpoint

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKCountermodel (Model)
open TypedSKGoalCodec (encode)
open TypedSKProofSearch (formulas trace search)
open P4WorldIndices (mask mask_fits markedStates)
open P4NegativeConeCode (pack packed_length conePlan cone_plan_value)
open P4NegativeRowsCode (edges atoms edgeRows atomRows ordered ordered_fin oneEdge oneAtom
  reverseFormulaTable flip_value edges_value atoms_value)
open private Scalar Scalar.code Scalar.value Scalar.correct
  arg lit fst snd comp pair dispatch dispatch_value
  comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode
open private packSweep columns_exact from CompactSaturation
open private prepared prepared_exact packed observationData
  m n sweepArgs rootFlag markAddress from ModelObservation
open private getBit bit_value multiply from BitmapRoundCode
open private flatMap_fin expand_canonical from ConeModel
open private deduplicated from WorldIndices

private theorem flat_filter {α β : Type} (xs : List α) (f : α → Option β) :
    xs.flatMap (fun x => (f x).toList) = xs.filterMap f := by
  induction xs with
  | nil => rfl
  | cons a xs ih =>
    cases h : f a <;> simp [h, ih]

private theorem orderedReversed (xs : List Nat) (f : Nat → Nat → List Nat) :
    ordered f xs.reverse = (List.finRange xs.length).flatMap (fun i => f (xs.get i) i.val) := by
  calc
    ordered f xs.reverse = _ := ordered_fin _ _
    _ = _ := congrArg (fun ys : List Nat => (List.finRange ys.length).flatMap (fun i => f (ys.get i) i.val))
      (List.reverse_reverse xs)


private theorem edge_list (ws : List Nat) :
    edges ws.reverse = ((List.finRange ws.length).flatMap fun i =>
      (List.finRange ws.length).filterMap fun j =>
        if P4ConeModel.maskLe (ws.get i) (ws.get j)
        then some (i.val, j.val) else none).map (fun p => Nat.pair p.1 p.2) := by
  unfold edges
  simp only [orderedReversed, List.map_flatMap]
  apply List.flatMap_congr
  intro i _
  rw [List.map_filterMap]
  rw [← flat_filter]
  apply List.flatMap_congr
  intro j _
  cases h : P4ConeModel.maskLe (ws.get i) (ws.get j) <;> simp [oneEdge, List.get_eq_getElem] at h ⊢ <;> assumption

private theorem atoms_list (u : List Ty) (m bits : Nat) (ws : List Nat) (unique : u.Nodup) :
    atoms m bits (u.reverse.map TypeFieldAST.ast) ws.reverse =
      ((List.finRange ws.length).flatMap fun i => u.filterMap fun
        | .atom a => if bits.testBit (ws.get i * m + u.idxOf (.atom a))
                      then some (i.val, a) else none
        | .arr _ _ => none).map (fun p => Nat.pair p.1 p.2) := by
  unfold atoms
  simp only [orderedReversed, List.map_flatMap]
  apply List.flatMap_congr
  intro i _
  rw [List.map_filterMap]
  have hmap (g : Nat → Nat → List Nat) :
      (List.finRange (u.map TypeFieldAST.ast).length).flatMap
        (fun j => g ((u.map TypeFieldAST.ast).get j) j.val) =
        (List.finRange u.length).flatMap (fun j => g (TypeFieldAST.ast (u.get j)) j.val) := by
    symm
    refine flatMap_fin (List.length_map _).symm _ _ ?_
    intro j
    simp [List.get_eq_getElem]
  rw [List.map_reverse, orderedReversed, hmap]
  have enumerates :
      (List.finRange u.length).map (fun j => u.get j) = u := by
    apply List.ext_getElem
    · simp
    · intro j hj _
      simp [List.get_eq_getElem]
  conv_rhs => rw [← enumerates]
  -- Match the original formula ordinal, including the positions of arrows.
  rw [List.filterMap_map]
  rw [← flat_filter]
  apply List.flatMap_congr
  intro j _
  have atIndex : u.idxOf (u.get j) = j.val := unique.idxOf_getElem j.val j.isLt
  cases row : u[j.val] with
  | atom a =>
    simp only [List.get_eq_getElem, row] at atIndex
    simp only [Function.comp_apply, oneAtom, List.get_eq_getElem, row, TypeFieldAST.ast, Nat.unpair_pair, eq_self, true_and]
    have same : (List.finRange u.length).map (fun j => u[j.val]) = u := enumerates
    simp only [same, atIndex]
    split <;> rfl
  | arr a b =>
    simp [Function.comp_apply, oneAtom, List.get_eq_getElem, row, TypeFieldAST.ast]

private theorem mask_min {r w : Nat} (h : P4ConeModel.maskLe r w = true) : r ≤ w := by
  have eq : r &&& w = r := of_decide_eq_true h
  simpa only [eq] using (Nat.and_le_right (n := r) (m := w))

private theorem cone_head (root k : Nat) :
    ((List.range k).filter (P4ConeModel.maskLe root)).head? =
      if root < k then some root else none := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [List.range_succ, List.filter_append, List.head?_append, ih]
    by_cases within : root < k
    · simp [within, show root < k + 1 by omega]
    · by_cases on : root = k
      · subst k
        simp [P4ConeModel.maskLe]
      · have after : ¬ root < k + 1 := by omega
        have off : P4ConeModel.maskLe root k = false := by
          cases h : P4ConeModel.maskLe root k
          · rfl
          · have := mask_min h
            omega
        simp [within, after, off]

private theorem root_zero (u : List Ty) (root : Nat) (hr : root < 2 ^ u.length) (bits : Nat) :
    (P4ConeModel.expand u u.length root bits).root = 0 := by
  have hh : (P4ConeModel.coneMasks u.length root).head? = some root := by
    simpa only [P4ConeModel.coneMasks, hr, ite_true] using cone_head root (2 ^ u.length)
  obtain ⟨tail, equal⟩ := List.head?_eq_some_iff.mp hh
  simp [P4ConeModel.expand, equal]

/-- Four complete fields. Both row counts are carried by the list encoding. -/
def payload (m : Model) : Nat :=
  Nat.pair (Nat.pair m.size m.root)
    (Nat.pair (pack (m.edges.map fun p => Nat.pair p.1 p.2))
      (pack (m.trueAtoms.map fun p => Nat.pair p.1 p.2)))

-- Input is (packed table,(width,(root,marks))). Build the shared cone once.
private def width : Scalar := comp fst snd
private def rootField : Scalar := comp fst (comp snd snd)
private def marks : Scalar := comp snd (comp snd snd)
private def modelInputs : Scalar :=
  pair (pair (pair width marks) (comp reverseFormulaTable (pair width fst)))
    (comp conePlan (pair width rootField))

private def modelRows : Scalar :=
  pair (pair (comp fst snd) (lit 0))
    (pair (comp edgeRows (pair (comp fst (comp fst fst)) snd)) (comp atomRows arg))

def modelPayload : Scalar := comp modelRows modelInputs

theorem model_payload_value (u : List Ty) (root bits : Nat)
    (bounded : root < 2 ^ u.length) (unique : u.Nodup) :
    Scalar.value modelPayload (Nat.pair (TypeFieldSequence.pack u)
      (P4ModelObservation.packet u.length root bits)) =
      payload (P4ConeModel.expand u u.length root bits) := by
  let ws := P4ConeModel.coneMasks u.length root
  have every : ∀ w ∈ ws.reverse, w < 2 ^ u.length := by
    intro w hw
    exact P4ConeModel.cone_mask_bound (List.mem_reverse.mp hw)
  change ∀ w ∈ (P4ConeModel.coneMasks u.length root).reverse, w < 2 ^ u.length at every
  simp only [modelPayload, modelInputs, modelRows, comp, pair, width, marks, rootField,
    P4ModelObservation.packet, fst, snd, arg, id_eq, Nat.unpair_pair, lit, flip_value,
    cone_plan_value _ _ bounded, edges_value _ _ every, atoms_value, packed_length, reverseFormulaTable]
  rw [edge_list, atoms_list _ _ _ _ unique, List.length_reverse]
  unfold payload
  rw [root_zero u root bounded]
  rfl

-- Keep the formula table from the actual shared preparation, alongside
-- the same old-mark bitmap used by the existing negative decision.
private def capture : Code := .comp (.pair .right packed) prepared
private def tableAndObservation : Scalar := pair fst (comp observationData snd)
private def onRequest : Code := .comp (Scalar.code tableAndObservation) capture

private theorem captures (Γ : List Ty) (a : Ty) :
    onRequest.eval (encode Γ a) =
      Part.some (Nat.pair (TypeFieldSequence.pack (formulas Γ a))
        (P4ModelObservation.packet (formulas Γ a).length (mask (formulas Γ a) Γ)
          (markedStates (formulas Γ a) (trace Γ a)))) := by
  have exactMarks := P4CompactSaturation.original_bitmap Γ a
  simp only [P4CompactSaturation.bitmap, packSweep, columns_exact,
    P4RawFormulaReader.reader_formulas, left_eval, right_eval, comp_eval, pair_eval,
    Nat.unpair_pair, Part.bind_some, Part.map_some] at exactMarks
  simp only [onRequest, capture, comp_eval, prepared_exact, pair_eval, packed, sweepArgs,
    m, n, left_eval, right_eval, Nat.unpair_pair, Part.bind_some, Part.map_some, exactMarks,
    tableAndObservation, observationData, comp, pair, fst, snd, P4ModelObservation.packet]

private def emitFields (serialize : Scalar) : Scalar :=
  pair fst (pair (lit 1) (comp serialize snd))

private def onNegative (serialize : Scalar) : Scalar :=
  dispatch (comp rootFlag (comp snd snd)) (emitFields serialize) (lit 0)

/-- Retain the request verbatim under the tag used by the original
negative wire, with a lossless numerical encoding of all four model fields. -/
def certificate : Code := .comp (Scalar.code (onNegative modelPayload)) (.pair .id onRequest)

theorem request_exact (Γ : List Ty) (a : Ty) :
    certificate.eval (encode Γ a) =
      Part.some ((TypedSKCountermodel.extract Γ a).elim 0 (fun model =>
        Nat.pair (encode Γ a) (Nat.pair 1 (payload model)))) := by
  have rootBit := P4CompactSaturation.original_decision Γ a
  simp only [P4CompactSaturation.decision, P4CompactSaturation.original_bitmap,
    P4RootAddress.root_exact, P4RootAddress.goal_index, Nat.add_zero, pair_eval, comp_eval,
    Part.bind_some, Part.map_some, Scalar.correct, bit_value, Part.some_inj] at rootBit
  have distinct : (formulas Γ a).Nodup := deduplicated _
  simp only [certificate, comp_eval, pair_eval, Code.eval_id, captures, Part.bind_some,
    Part.map_some, Scalar.correct, onNegative, dispatch_value, emitFields, comp, pair, fst, snd,
    Nat.unpair_pair, rootFlag, markAddress, lit]
  change Part.some (if Scalar.value _ _ = 0 then _ else _) = _
  simp only [P4ModelObservation.packet, Nat.unpair_pair, multiply,
    bit_value, rootBit]
  cases finding : search Γ a
  · have sealedModel := model_payload_value (formulas Γ a) (mask (formulas Γ a) Γ)
      (markedStates (formulas Γ a) (trace Γ a)) (mask_fits _ _) distinct
    have handoff := expand_canonical (formulas Γ a) Γ (trace Γ a) distinct
    simp only [TypedSKCountermodel.extract, finding, Bool.false_eq_true, ite_false, Option.elim_some]
    simp only [P4ModelObservation.packet.eq_1] at sealedModel
    simp only [sealedModel, handoff, ite_true]
  · simp [TypedSKCountermodel.extract, finding]

#print axioms model_payload_value
#print axioms request_exact
end D5.S0.Rewriting.P4NegativeModelEndpoint
