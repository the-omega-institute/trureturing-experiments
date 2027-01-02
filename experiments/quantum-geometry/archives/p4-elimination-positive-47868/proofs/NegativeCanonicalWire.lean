import NegativeWireFields
import NegativeWireBufferExact

set_option autoImplicit false
namespace D5.S0.Rewriting.P4NegativeCanonicalWire

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKCodec (Bits)
open TypedSKCountermodel (Model)
open P4NegativeConeCode (pack packed_length)
open P4NegativeRowsCode (listHead listTail head_value tail_value)
open P4NegativeWireBuffer (buffer encodeBuffer encode_value)
open P4NegativeWireFields (appendField append_field fieldLimit)
open private putRows putNat body from D5.S0.Rewriting.TypedSKNegativeProofWire
open private Scalar Scalar.code Scalar.value Scalar.correct
  arg lit fst snd comp pair repeatStep dispatch dispatch_value
  comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode
open private equalFlag equalFlag_value lessFlag lessFlag_value from PairBoundaryCode

private def pairFields : Scalar :=
  comp appendField (pair (comp snd fst) (comp appendField (pair (comp fst fst) snd)))
private def natBlock (n : Nat) : Bits := TypedSKGoalCodec.field n.bits []


private theorem put_nat_append (n : Nat) (rest : Bits) :
    putNat n rest = natBlock n ++ rest := by
  unfold putNat natBlock
  induction n.bits with
  | nil => rfl
  | cons a as ih => simp [TypedSKGoalCodec.field, ih]

private theorem pair_append (a b : Nat) (xs : Bits)
    (af : a.bits.length ≤ fieldLimit) (bf : b.bits.length ≤ fieldLimit) :
    Scalar.value pairFields (Nat.pair (Nat.pair a b) (buffer xs)) =
      buffer (xs ++ putNat a (putNat b [])) := by
  simp only [pairFields, comp, pair, fst, snd, Nat.unpair_pair,
    ← natBlock.eq_1,
    append_field _ _ af, append_field _ _ bf, put_nat_append, ← natBlock.eq_1, List.append_assoc, List.append_nil]

private def rowStep : Scalar := pair (comp listTail fst)
  (comp pairFields (pair (comp listHead fst) snd))

private def appendRows : Scalar :=
  comp snd (comp (repeatStep rowStep) (pair arg (comp fst fst)))

private def rowCodes (xs : List (Nat × Nat)) : List Nat :=
  xs.map fun p => Nat.pair p.1 p.2

private def rowFits (p : Nat × Nat) : Prop :=
  p.1.bits.length ≤ fieldLimit ∧ p.2.bits.length ≤ fieldLimit

private theorem rowLoop (rows : List (Nat × Nat)) (xs : Bits)
    (fits : ∀ p ∈ rows, rowFits p) :
    ((Scalar.value rowStep)^[rows.length]) (Nat.pair (pack (rowCodes rows)) (buffer xs)) =
      Nat.pair 0 (buffer (xs ++ putRows rows [])) := by
  induction rows generalizing xs with
  | nil => simp [rowCodes, pack, putRows]
  | cons p rows ih =>
    obtain ⟨a,b⟩ := p
    have one := fits (a,b) List.mem_cons_self
    rw [List.length_cons, Function.iterate_succ_apply]
    have stepExact : Scalar.value rowStep (Nat.pair (pack (rowCodes ((a,b) :: rows))) (buffer xs)) =
        Nat.pair (pack (rowCodes rows)) (buffer (xs ++ putNat a (putNat b []))) := by
      simp only [rowStep, comp, pair, fst, snd, rowCodes, List.map_cons, Nat.unpair_pair,
      head_value, tail_value, pair_append _ _ _ one.1 one.2]
    rw [stepExact, ih _ (fun p hp => fits p (List.mem_cons_of_mem _ hp))]
    simp only [List.append_assoc, putRows, put_nat_append, List.append_nil]

private theorem rows_append (rows : List (Nat × Nat)) (xs : Bits)
    (fits : ∀ p ∈ rows, rowFits p) :
    Scalar.value appendRows (Nat.pair (pack (rowCodes rows)) (buffer xs)) =
      buffer (xs ++ putRows rows []) := by
  simp only [appendRows, comp, repeatStep, pair, arg, fst, snd, Nat.unpair_pair,
    packed_length, rowCodes, List.length_map, id_eq]
  -- Refold the mapped list to match the checked row loop.
  have result := rowLoop rows xs fits
  unfold rowCodes at result
  rw [result, Nat.unpair_pair]

private def countAndRows : Scalar := comp appendRows
  (pair fst (comp appendField (pair (comp fst fst) snd)))

private def rowsBlock (rows : List (Nat × Nat)) : Bits := putRows rows []

private theorem put_rows_append (rows : List (Nat × Nat)) (rest : Bits) :
    putRows rows rest = rowsBlock rows ++ rest := by
  induction rows with
  | nil => rfl
  | cons p ps ih =>
    obtain ⟨a,b⟩ := p
    simp only [rowsBlock, putRows, put_nat_append, ih, List.append_assoc]

private theorem counted_append (rows : List (Nat × Nat)) (xs : Bits)
    (count : rows.length.bits.length ≤ fieldLimit) (fits : ∀ p ∈ rows, rowFits p) :
    Scalar.value countAndRows (Nat.pair (pack (rowCodes rows)) (buffer xs)) =
      buffer (xs ++ putNat rows.length (putRows rows [])) := by
  simp only [countAndRows, comp, pair, fst, snd, Nat.unpair_pair, packed_length, rowCodes,
    List.length_map, append_field _ _ count]
  -- The original putNat is the same delimiter field used by the object.
  have appended := rows_append rows (xs ++ putNat rows.length []) fits
  simp only [rowCodes, putNat] at appended
  change Scalar.value appendRows _ = buffer (xs ++ putNat rows.length (putRows rows []))
  rw [appended, put_nat_append rows.length]
  simp only [natBlock, List.append_assoc]

private def headFields : Scalar := comp pairFields (pair fst (lit (buffer [])))
private def afterEdges : Scalar := comp countAndRows (pair (comp fst snd) headFields)
private def bodyWriter : Scalar := comp countAndRows (pair (comp snd snd) afterEdges)

def FieldsFit (model : Model) : Prop :=
  model.size.bits.length ≤ fieldLimit ∧ model.root.bits.length ≤ fieldLimit ∧
    model.edges.length.bits.length ≤ fieldLimit ∧
    model.trueAtoms.length.bits.length ≤ fieldLimit ∧
    (∀ p ∈ model.edges, rowFits p) ∧
    (∀ p ∈ model.trueAtoms, rowFits p)

theorem body_value (model : Model) (fits : FieldsFit model) :
    Scalar.value bodyWriter (P4NegativeModelEndpoint.payload model) =
      buffer (body model) := by
  rcases fits with ⟨s,r,ne,na,edges,atoms⟩
  simp only [bodyWriter, afterEdges, headFields, P4NegativeModelEndpoint.payload,
    comp, pair, fst, snd, Nat.unpair_pair, lit, pair_append _ _ _ s r]
  have edgeBits := counted_append model.edges (putNat model.size (putNat model.root [])) ne edges
  simp only [List.nil_append, rowCodes] at edgeBits ⊢
  rw [edgeBits]
  have atomBits := counted_append model.trueAtoms
    (putNat model.size (putNat model.root []) ++ putNat model.edges.length (putRows model.edges []))
    na atoms
  simp only [rowCodes] at atomBits
  rw [atomBits]
  simp only [body, put_nat_append, put_rows_append, List.append_assoc, List.append_nil]

-- Body output contains its own produced length and overflow flag.
private def trustedWidth : Scalar := comp lessFlag (pair (comp fst (comp fst snd)) (lit 33))
private def oversized : Scalar := comp snd (comp fst snd)
private def envelope : Scalar := pair fst (pair (lit 1) (comp encodeBuffer snd))
private def ifFits : Scalar := dispatch trustedWidth (lit 0) (dispatch oversized envelope (lit 0))
private def makeWire : Scalar := comp ifFits (pair fst (comp bodyWriter (comp snd snd)))
private def hasNegativeTag : Scalar := comp equalFlag (pair (comp fst snd) (lit 1))

/-- Translate the actual object fragment without a host serializer. Returning
zero also covers the documented bounded serializer's overflow. -/
def serialize : Scalar := dispatch hasNegativeTag (lit 0) makeWire

def Fits (model : Model) : Prop :=
  FieldsFit model ∧ (body model).length ≤ 32 ∧ ((body model).drop 28).any id = false

theorem serializer_value (Γ : List Ty) (a : Ty) (model : Model) (fit : Fits model) :
    Scalar.value serialize
      (Nat.pair (TypedSKGoalCodec.encode Γ a) (Nat.pair 1 (P4NegativeModelEndpoint.payload model))) =
      TypedSKNegativeProofWire.encodeNegative Γ a model := by
  rcases fit with ⟨fields, width, data⟩
  have short : (body model).length < 33 := by omega
  simp only [serialize, dispatch_value, hasNegativeTag, equalFlag_value, comp, pair, fst, snd,
    lit, Nat.unpair_pair, ite_true, Nat.one_ne_zero, ite_false, makeWire,
    body_value _ fields, ifFits, trustedWidth, oversized, buffer, lessFlag_value, short,
    data, Bool.false_eq_true, envelope]
  have convert := encode_value (body model) data
  simp only [buffer, data, Bool.false_eq_true, ite_false] at convert
  rw [convert]
  rfl

theorem serializer_overflow (Γ : List Ty) (a : Ty) (model : Model)
    (fields : FieldsFit model) (cap : ¬ ((body model).length ≤ 32 ∧ ((body model).drop 28).any id = false)) :
    Scalar.value serialize
      (Nat.pair (TypedSKGoalCodec.encode Γ a) (Nat.pair 1 (P4NegativeModelEndpoint.payload model))) = 0 := by
  simp only [serialize, dispatch_value, hasNegativeTag, equalFlag_value, comp, pair, fst, snd,
    lit, Nat.unpair_pair, ite_true, Nat.one_ne_zero, ite_false, makeWire, body_value _ fields,
    ifFits, trustedWidth, oversized, buffer, lessFlag_value]
  by_cases width : (body model).length < 33
  · have data : ((body model).drop 28).any id = true := by
      cases bit : ((body model).drop 28).any id
      · exact (cap ⟨by omega, bit⟩).elim
      · rfl
    simp only [width, ite_true, Nat.one_ne_zero, ite_false, data]
  · simp only [width, ite_false, ite_true]

theorem serializer_zero : Scalar.value serialize 0 = 0 := by
  simp [serialize, dispatch_value, hasNegativeTag, comp, pair, fst, snd, lit,
    equalFlag_value, show Nat.unpair 0 = (0, 0) from rfl]

/-- Only input is the original numerical request, through the guarded saturation endpoint. -/
def wire : Code := .comp (Scalar.code serialize) P4NegativeIngress.certificate

theorem negative_wire (Γ : List Ty) (a : Ty) (model : Model)
    (witness : TypedSKCountermodel.extract Γ a = some model) (fit : Fits model) :
    wire.eval (TypedSKGoalCodec.encode Γ a) =
      Part.some (TypedSKNegativeProofWire.encodeNegative Γ a model) := by
  simp only [wire, comp_eval, P4NegativeIngress.request_exact, witness, Option.elim_some,
    Part.bind_some, Scalar.correct, serializer_value _ _ _ fit]

theorem wire_overflow (Γ : List Ty) (a : Ty) (model : Model)
    (witness : TypedSKCountermodel.extract Γ a = some model) (fields : FieldsFit model)
    (cap : ¬ ((body model).length ≤ 32 ∧ ((body model).drop 28).any id = false)) :
    wire.eval (TypedSKGoalCodec.encode Γ a) = Part.some 0 := by
  simp only [wire, comp_eval, P4NegativeIngress.request_exact, witness, Option.elim_some,
    Part.bind_some, Scalar.correct, serializer_overflow _ _ _ fields cap]

theorem malformed (raw : Nat) (bad : TypedSKGoalCodec.decode raw = none) :
    wire.eval raw = Part.some 0 := by
  simp only [wire, comp_eval, P4NegativeIngress.malformed raw bad, Part.bind_some,
    Scalar.correct, serializer_zero]

theorem no_model (Γ : List Ty) (a : Ty)
    (positive : TypedSKCountermodel.extract Γ a = none) :
    wire.eval (TypedSKGoalCodec.encode Γ a) = Part.some 0 := by
  simp only [wire, comp_eval, P4NegativeIngress.request_exact, positive, Option.elim_none,
    Part.bind_some, Scalar.correct, serializer_zero]

#print axioms negative_wire
#print axioms wire_overflow
#print axioms malformed
#print axioms no_model
end D5.S0.Rewriting.P4NegativeCanonicalWire
