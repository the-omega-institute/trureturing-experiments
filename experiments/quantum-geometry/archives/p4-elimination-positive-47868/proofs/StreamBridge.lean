import StreamingBody

set_option autoImplicit false
namespace D5.S0.Rewriting.P4StreamBridge

open TypedSKCodec (Bits)
open P4StreamRows (visits edgeStream atomStream edge_stream atom_stream streamEdges streamAtoms)
open P4StreamingBody (edgeRows atomRows)
open P4StreamWindow (buffer fieldLimit)
open private emit emit_value count rowsEmit from StreamingBody
open private putRows putNat from D5.S0.Rewriting.TypedSKNegativeProofWire
open private put_rows_append rowsBlock from NegativeCanonicalWire
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd comp inc
  from D5.S0.Rewriting.TypedSKRunCode

private def enum {α : Type} (g : Nat → Nat → List α) (i : Nat) (xs : List Nat) : List α :=
  match xs with
  | [] => []
  | x :: xs => g x i ++ enum g (i+1) xs

private theorem visit_enum {α β : Type} (xs : List Nat) (i : Nat)
    (g : Nat → Nat → List α) (f : Nat → Nat → β → β)
    (pack : List α → β) (prior : List α) (fit : α → Prop)
    (ok : ∀ r ∈ enum g i xs, fit r)
    (one : ∀ x j (tail : List α), (∀ r ∈ g x j, fit r) →
      f x j (pack tail) = pack (tail ++ g x j)) :
    visits f i xs (pack prior) = pack (prior ++ enum g i xs) := by
  induction xs generalizing i prior with
  | nil => simp [visits, enum]
  | cons x xs ih =>
    rw [visits, one x i prior (fun r hr => ok r (by simp [enum, hr]))]
    rw [ih _ _ (fun r hr => ok r (by simp [enum, hr]))]
    simp only [enum, List.append_assoc]

private def es (w i v j : Nat) : List (Nat × Nat) :=
  if P4ConeModel.maskLe w v then [(i,j)] else []

private def ats (m bitmap w i typ k : Nat) : List (Nat × Nat) :=
  if typ.unpair.1 = 0 ∧ bitmap.testBit (w*m+k) then [(i, typ.unpair.2)] else []

private theorem edge_fold {β : Type} (f : Nat → Nat → β → β) (g : List (Nat × Nat) → β)
    (pred : Nat × Nat → Prop) (ws : List Nat) (prior : List (Nat × Nat))
    (covers : ∀ p ∈ enum (fun w i => enum (es w i) 0 ws) 0 ws, pred p)
    (one : ∀ a b tail, pred (a,b) → f a b (g tail) = g (tail ++ [(a,b)])) :
    edgeStream f ws (g prior) =
      g (prior ++ enum (fun w i => enum (es w i) 0 ws) 0 ws) := by
  apply visit_enum _ _ _ _ _ _ pred covers
  intro w i tail okay
  apply visit_enum _ _ _ _ _ _ pred okay
  intro v j old includes
  by_cases h : P4ConeModel.maskLe w v = true
  · simp only [h, ite_true, es] at ⊢ includes
    exact one i j old (includes (i,j) List.mem_cons_self)
  · simp [es, h]

private theorem atom_fold {β : Type} (f : Nat → Nat → β → β) (g : List (Nat × Nat) → β)
    (pred : Nat × Nat → Prop) (m bitmap : Nat) (asts ws : List Nat) (prior : List (Nat × Nat))
    (covers : ∀ p ∈ enum (fun w i => enum (ats m bitmap w i) 0 asts) 0 ws, pred p)
    (one : ∀ a b tail, pred (a,b) → f a b (g tail) = g (tail ++ [(a,b)])) :
    atomStream f m bitmap asts ws (g prior) =
      g (prior ++ enum (fun w i => enum (ats m bitmap w i) 0 asts) 0 ws) := by
  apply visit_enum _ _ _ _ _ _ pred covers
  intro w i tail okay
  apply visit_enum _ _ _ _ _ _ pred okay
  intro typ k old includes
  by_cases h : typ.unpair.1 = 0 ∧ bitmap.testBit (w*m+k) = true
  · simp only [h, ats] at ⊢ includes
    exact one i typ.unpair.2 old (includes (i,typ.unpair.2) List.mem_cons_self)
  · simp [ats, h]

private theorem edgeRows_enum (ws : List Nat) :
    edgeRows ws = enum (fun w i => enum (es w i) 0 ws) 0 ws := by
  simpa only [edgeRows, id_eq, List.nil_append] using
    (edge_fold rowsEmit id (fun _ => True) ws [] (by simp) (by intros; rfl))

private theorem atomRows_enum (m bitmap : Nat) (asts ws : List Nat) :
    atomRows m bitmap asts ws = enum (fun w i => enum (ats m bitmap w i) 0 asts) 0 ws := by
  simpa only [atomRows, id_eq, List.nil_append] using
    (atom_fold rowsEmit id (fun _ => True) m bitmap asts ws [] (by simp) (by intros; rfl))

private theorem countEdge (m : Nat) (ws : List Nat) (bound : ∀ w ∈ ws, w < 2 ^ m) :
    Scalar.value (streamEdges count) (Nat.pair m (Nat.pair (P4NegativeConeCode.pack ws) 0)) =
      (edgeRows ws).length := by
  rw [edge_stream _ (fun _ _ n => n+1) _ _ bound _ (by simp [count, comp, inc, snd])]
  have outcome := edge_fold (fun _ _ n => n+1) List.length (fun _ => True) ws []
    (by simp) (by simp)
  simpa only [List.length_nil, List.nil_append, ← edgeRows_enum] using outcome

private theorem countAtom (m bitmap : Nat) (asts ws : List Nat) :
    Scalar.value (streamAtoms count)
      (Nat.pair (Nat.pair (Nat.pair m bitmap) (P4NegativeConeCode.pack asts))
        (Nat.pair (P4NegativeConeCode.pack ws) 0)) = (atomRows m bitmap asts ws).length := by
  rw [atom_stream _ (fun _ _ n => n+1) _ _ _ _ _ (by simp [count, comp, inc, snd])]
  have outcome := atom_fold (fun _ _ n => n+1) List.length (fun _ => True) m bitmap asts ws []
    (by simp) (by simp)
  simpa only [List.length_nil, List.nil_append, ← atomRows_enum] using outcome

private def rowFits (p : Nat × Nat) : Prop :=
  p.1.bits.length ≤ fieldLimit ∧ p.2.bits.length ≤ fieldLimit

private theorem putRows_join (xs ys : List (Nat × Nat)) :
    putRows (xs ++ ys) [] = putRows xs [] ++ putRows ys [] := by
  have append (rest : Bits) : putRows (xs ++ ys) rest = putRows xs (putRows ys rest) := by
    induction xs with
    | nil => rfl
    | cons p ps ih =>
      obtain ⟨a,b⟩ := p
      simp only [List.cons_append, putRows, ih]
  rw [append, put_rows_append]
  rfl

private theorem sealed_emit (o i j : Nat) (prior : Bits) (rows : List (Nat × Nat))
    (fits : rowFits (i,j)) :
    Scalar.value emit (Nat.pair (Nat.pair i j) (buffer o (prior ++ putRows rows []))) =
      buffer o (prior ++ putRows (rows ++ [(i,j)]) []) := by
  rw [emit_value _ _ _ _ fits.1 fits.2, List.append_assoc, putRows_join]
  rfl

theorem edge_window (m o : Nat) (ws : List Nat) (prior : Bits)
    (bound : ∀ w ∈ ws, w < 2 ^ m) (fits : ∀ p ∈ edgeRows ws, rowFits p) :
    Scalar.value (streamEdges emit) (Nat.pair m (Nat.pair (P4NegativeConeCode.pack ws) (buffer o prior))) =
      buffer o (prior ++ putRows (edgeRows ws) []) := by
  rw [edge_stream _ (fun i j a => Scalar.value emit (Nat.pair (Nat.pair i j) a)) _ _ bound _ (by intros; rfl)]
  have outcome := edge_fold (fun i j a => Scalar.value emit (Nat.pair (Nat.pair i j) a))
    (fun rows => buffer o (prior ++ putRows rows [])) rowFits ws []
    (edgeRows_enum ws ▸ fits) (fun i j tail h => sealed_emit o i j prior tail h)
  simpa only [putRows, List.append_nil, List.nil_append, ← edgeRows_enum] using outcome

theorem atom_window (m bitmap o : Nat) (asts ws : List Nat) (prior : Bits)
    (fits : ∀ p ∈ atomRows m bitmap asts ws, rowFits p) :
    Scalar.value (streamAtoms emit)
      (Nat.pair (Nat.pair (Nat.pair m bitmap) (P4NegativeConeCode.pack asts))
        (Nat.pair (P4NegativeConeCode.pack ws) (buffer o prior))) =
      buffer o (prior ++ putRows (atomRows m bitmap asts ws) []) := by
  rw [atom_stream _ (fun i j a => Scalar.value emit (Nat.pair (Nat.pair i j) a)) _ _ _ _ _ (by intros; rfl)]
  have outcome := atom_fold (fun i j a => Scalar.value emit (Nat.pair (Nat.pair i j) a))
    (fun rows => buffer o (prior ++ putRows rows [])) rowFits m bitmap asts ws []
    (atomRows_enum m bitmap asts ws ▸ fits) (fun i j tail h => sealed_emit o i j prior tail h)
  simpa only [putRows, List.append_nil, List.nil_append, ← atomRows_enum] using outcome


open P4NegativeRowsCode (ordered edges atoms oneEdge oneAtom)
open private edge_list atoms_list from NegativeModelEndpoint

private theorem enum_append {α : Type} (f : Nat → Nat → List α) (i : Nat) (xs ys : List Nat) :
    enum f i (xs ++ ys) = enum f i xs ++ enum f (i + xs.length) ys := by
  induction xs generalizing i with
  | nil => simp [enum]
  | cons x xs ih =>
    simp only [List.cons_append, enum, ih, List.length_cons, List.append_assoc]
    have same : i + 1 + xs.length = i + (xs.length + 1) := by omega
    rw [same]

private theorem enum_ord (f : Nat → Nat → List Nat) (i : Nat) (xs : List Nat) :
    enum f i xs = ordered (fun x j => f x (i+j)) xs.reverse := by
  induction xs using List.reverseRecOn with
  | nil => rfl
  | append_singleton xs x ih =>
    rw [enum_append, List.reverse_append, List.reverse_singleton, List.singleton_append, ordered, ih]
    simp [enum]

private theorem enum_zero (f : Nat → Nat → List Nat) (xs : List Nat) :
    enum f 0 xs = ordered f xs.reverse := by simpa using enum_ord f 0 xs

private theorem map_enum {α β : Type} (g : α → β) (f : Nat → Nat → List α)
    (i : Nat) (xs : List Nat) :
    (enum f i xs).map g = enum (fun x j => (f x j).map g) i xs := by
  induction xs generalizing i with
  | nil => rfl
  | cons x xs ih => simp [enum, ih]

private def pairRow (p : Nat × Nat) := Nat.pair p.1 p.2

private theorem edge_ids (ws : List Nat) :
    (edgeRows ws).map pairRow = edges ws.reverse := by
  simp only [edgeRows_enum, map_enum, enum_zero, edges]
  congr 1
  funext w i
  congr 1
  funext v j
  by_cases guard : P4ConeModel.maskLe w v = true <;> simp [es, oneEdge, pairRow, guard]

private theorem atom_ids (m bitmap : Nat) (asts ws : List Nat) :
    (atomRows m bitmap asts ws).map pairRow = atoms m bitmap asts.reverse ws.reverse := by
  simp only [atomRows_enum, map_enum, enum_zero, atoms]
  congr 1
  funext w i
  congr 1
  funext typ k
  by_cases guard : typ.unpair.1 = 0 ∧ bitmap.testBit (w*m+k) = true <;> simp [ats, oneAtom, pairRow, guard]

private theorem inject_rows {xs ys : List (Nat × Nat)} (same : xs.map pairRow = ys.map pairRow) :
    xs = ys := by
  have invert (rows : List (Nat × Nat)) : (rows.map pairRow).map Nat.unpair = rows := by
    induction rows with
    | nil => rfl
    | cons p ps ih => simp [pairRow, ih]
  rw [← invert xs, ← invert ys, same]

theorem edge_model (u : List TypedSK.Ty) (m root bitmap : Nat) :
    edgeRows (P4ConeModel.coneMasks m root) = (P4ConeModel.expand u m root bitmap).edges := by
  apply inject_rows
  rw [edge_ids, edge_list]
  rfl

theorem atom_model (u : List TypedSK.Ty) (m root bitmap : Nat) (unique : u.Nodup) :
    atomRows m bitmap (u.map TypeFieldAST.ast) (P4ConeModel.coneMasks m root) =
      (P4ConeModel.expand u m root bitmap).trueAtoms := by
  apply inject_rows
  rw [atom_ids, ← List.map_reverse, atoms_list _ _ _ _ unique]
  rfl


open P4NegativeConeCode (cone_plan_value packed_length)
open P4StreamRows (reverse_value)
open P4NegativeRowsCode (flip_value reverseFormulaTable)
open P4StreamWindow (append_field)
open P4StreamingBody (listedBody window)
open private modelInputs width marks rootField
  from NegativeModelEndpoint
open private plan from StreamingBody
open private emitAtoms emitAtomCount emitEdges emitEdgeCount emitRoot emitSize initial
  edgeCount atomCount edgeArgs atomArgs from StreamingBody
open private root_zero from NegativeModelEndpoint
open private body from D5.S0.Rewriting.TypedSKNegativeProofWire
open private put_nat_append from NegativeCanonicalWire
open private pair lit from D5.S0.Rewriting.TypedSKRunCode

private theorem plan_exact (u : List TypedSK.Ty) (root bitmap : Nat) (bound : root < 2^u.length) :
    Scalar.value plan (Nat.pair (TypeFieldSequence.pack u) (P4ModelObservation.packet u.length root bitmap)) =
      Nat.pair (Nat.pair (Nat.pair u.length bitmap) (P4NegativeConeCode.pack (u.map TypeFieldAST.ast)))
        (P4NegativeConeCode.pack (P4ConeModel.coneMasks u.length root)) := by
  simp only [plan, modelInputs, comp, pair, fst, snd, width, marks, rootField,
    P4ModelObservation.packet, Nat.unpair_pair, reverseFormulaTable, flip_value, cone_plan_value _ _ bound,
    reverse_value, List.map_reverse, List.reverse_reverse]

structure BodyFits (model : TypedSKCountermodel.Model) : Prop where
  size : model.size.bits.length ≤ fieldLimit
  edgesCount : model.edges.length.bits.length ≤ fieldLimit
  atomCount : model.trueAtoms.length.bits.length ≤ fieldLimit
  edges : ∀ p ∈ model.edges, rowFits p
  atoms : ∀ p ∈ model.trueAtoms, rowFits p

/-- For every offset, the direct object traversal selects the corresponding
delimiter window of the original P3 model in the original wire order. -/
theorem window_model (u : List TypedSK.Ty) (root bitmap offset : Nat)
    (bounded : root < 2^u.length) (unique : u.Nodup)
    (fits : BodyFits (P4ConeModel.expand u u.length root bitmap)) :
    Scalar.value window
      (Nat.pair (Nat.pair (TypeFieldSequence.pack u) (P4ModelObservation.packet u.length root bitmap)) offset) =
      buffer offset (body (P4ConeModel.expand u u.length root bitmap)) := by
  let ws := P4ConeModel.coneMasks u.length root
  let asts := u.map TypeFieldAST.ast
  let model := P4ConeModel.expand u u.length root bitmap
  have all : ∀ w ∈ ws, w < 2^u.length := fun _ h => P4ConeModel.cone_mask_bound h
  have esEq : edgeRows ws = model.edges := edge_model _ _ _ _
  have asEq : atomRows u.length bitmap asts ws = model.trueAtoms := atom_model _ _ _ _ unique
  have validSize : ws.length.bits.length ≤ fieldLimit := fits.size
  have esFit : ∀ p ∈ edgeRows ws, rowFits p := by rw [esEq]; exact fits.edges
  have asFit : ∀ p ∈ atomRows u.length bitmap asts ws, rowFits p := by rw [asEq]; exact fits.atoms
  have zfit : (0 : Nat).bits.length ≤ fieldLimit := by decide
  have empty : Nat.pair offset (Nat.pair 0 0) = buffer offset [] := by simp [buffer, Lax51Proofs.RamToTM.bitsValue]
  have wsEq : P4ConeModel.coneMasks u.length root = ws := rfl
  have astsEq : u.map TypeFieldAST.ast = asts := rfl
  have sizeEq : model.size = ws.length := rfl
  simp only [window, comp, pair, fst, snd, Nat.unpair_pair, plan_exact _ _ _ bounded,
    emitAtoms, emitAtomCount, emitEdges, emitEdgeCount, emitRoot, emitSize, initial,
    edgeCount, atomCount, edgeArgs, atomArgs, lit, packed_length, wsEq, astsEq,
    countEdge _ _ all, countAtom, empty, append_field _ _ _ validSize,
    append_field _ _ _ zfit]
  have edgeCountFits : (edgeRows ws).length.bits.length ≤ fieldLimit := by rw [esEq]; exact fits.edgesCount
  have atomCountFits : (atomRows u.length bitmap asts ws).length.bits.length ≤ fieldLimit := by
    rw [asEq]
    exact fits.atomCount
  rw [append_field offset _ _ edgeCountFits, edge_window _ _ _ _ all esFit,
    append_field offset _ _ atomCountFits, atom_window _ _ _ _ _ _ asFit, esEq, asEq]
  change _ = buffer offset (body model)
  have natCat (n : Nat) (rest : Bits) : putNat n rest = putNat n [] ++ rest :=
    put_nat_append n rest
  have rowsCat (xs : List (Nat × Nat)) (rest : Bits) : putRows xs rest = putRows xs [] ++ rest :=
    put_rows_append xs rest
  simp only [body, show model.root = 0 from root_zero u root bounded bitmap, sizeEq,
    List.append_assoc, List.nil_append]
  rw [← natCat model.trueAtoms.length (putRows model.trueAtoms []),
    ← rowsCat model.edges (putNat model.trueAtoms.length (putRows model.trueAtoms [])),
    ← natCat model.edges.length _,
    ← natCat 0 _,
    ← natCat ws.length _]

#print axioms edge_window
#print axioms atom_window
#print axioms edge_model
#print axioms atom_model
#print axioms window_model
end D5.S0.Rewriting.P4StreamBridge
