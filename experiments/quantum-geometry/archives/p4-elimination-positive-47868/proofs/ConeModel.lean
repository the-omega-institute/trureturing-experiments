import ModelObservation
import D5.S0.Rewriting.TypedSKCountermodel

set_option autoImplicit false
namespace D5.S0.Rewriting.P4ConeModel

open TypedSK (Ty)
open TypedSKProofSearch (Entry formulas project search trace)
open TypedSKCountermodel (Model check extract)
open P4WorldIndices (world mask mask_fits decode_mask world_reads_original
  state_reads_original markedStates markedStates_reads)
open private member_bit from BitmapRoundCode
open private deduplicated from WorldIndices
open private contexts contexts_length world_subset marked marked_iff Marked
  from D5.S0.Rewriting.TypedSKProofSearch
open private subsetB subsetB_iff cone canonical coneWorld edge_iff atom_iff
  numberedEdges numberedAtoms from D5.S0.Rewriting.TypedSKCountermodel

/-- The absolute masks share the original P1 column order. -/
def maskLe (w v : Nat) : Bool := decide (w &&& v = w)

theorem maskLe_iff_bits (w v : Nat) :
    maskLe w v = true ↔ ∀ i, w.testBit i = true → v.testBit i = true := by
  simp only [maskLe, decide_eq_true_eq]
  constructor
  · intro eq i set
    have bit := congrArg (fun n => Nat.testBit n i) eq
    simpa only [Nat.testBit_and, set, Bool.true_and] using bit
  · intro included
    apply Nat.eq_of_testBit_eq
    intro i
    rw [Nat.testBit_and]
    cases b : w.testBit i
    · rfl
    · simp [included i b]

private theorem world_in_order (u : List Ty) {w : Nat} (hw : w < 2 ^ u.length) :
    world u w ∈ contexts u := by
  rw [← world_reads_original u w hw]
  exact List.getElem_mem _

theorem maskLe_world (u : List Ty) (w v : Nat) (unique : u.Nodup)
    (hw : w < 2 ^ u.length) (hv : v < 2 ^ u.length) :
    maskLe w v = true ↔ world u w ⊆ world u v := by
  rw [maskLe_iff_bits]
  constructor
  · intro bits a has
    have inU := world_subset (world_in_order u hw) has
    apply of_decide_eq_true
    rw [member_bit u v a unique hv inU]
    apply bits
    rw [← member_bit u w a unique hw inU]
    exact decide_eq_true has
  · intro inclusion i has
    by_cases hi : i < u.length
    · let j := u.length - 1 - i
      have hj : j < u.length := by dsimp [j]; omega
      let a := u[j]
      have inU : a ∈ u := List.getElem_mem hj
      have pos : u.length - 1 - u.idxOf a = i := by
        rw [show u.idxOf a = j from unique.idxOf_getElem j hj]
        dsimp [j]
        omega
      have lw := member_bit u w a unique hw inU
      have rv := member_bit u v a unique hv inU
      rw [pos] at lw rv
      rw [← rv]
      exact decide_eq_true (inclusion (of_decide_eq_true (lw.trans has)))
    · have high := Nat.lt_of_lt_of_le hw (Nat.pow_le_pow_right (by decide) (Nat.le_of_not_gt hi))
      rw [Nat.testBit_lt_two_pow high] at has
      cases has

/-- Absolute masks of the rooted cone, in ascending order. -/
def coneMasks (m root : Nat) : List Nat := (List.range (2 ^ m)).filter (maskLe root)

theorem contexts_are_mask_order (u : List Ty) :
    (List.range (2 ^ u.length)).map (world u) = contexts u := by
  apply List.ext_getElem
  · simp [contexts_length]
  · intro i h _
    have bound : i < 2 ^ u.length := by simpa only [List.length_map, List.length_range] using h
    rw [List.getElem_map, List.getElem_range, world_reads_original u i bound]

theorem cone_order (u Γ : List Ty) (unique : u.Nodup) :
    (coneMasks u.length (mask u Γ)).map (world u) = cone u (project u Γ) := by
  rw [cone, ← contexts_are_mask_order u, List.filter_map, coneMasks]
  congr 1
  apply List.filter_congr
  intro w hw
  apply Bool.eq_iff_iff.mpr
  simp only [Function.comp_apply, subsetB_iff, ← decode_mask u Γ]
  exact maskLe_world u _ w unique (mask_fits u Γ) (List.mem_range.mp hw)

theorem cone_mask_bound {m root w : Nat} (h : w ∈ coneMasks m root) : w < 2 ^ m :=
  List.mem_range.mp (List.mem_filter.mp h).1

/-- Read the exact original saturation bit for a domain formula. -/
theorem marked_at (u : List Ty) (table : List Entry) (w : Nat) (a : Ty)
    (hw : w < 2 ^ u.length) (ha : a ∈ u) :
    (markedStates u table).testBit (w * u.length + u.idxOf a) =
      marked table (world u w, a) := by
  have hi := List.idxOf_lt_length_of_mem ha
  obtain ⟨valid, state⟩ := state_reads_original u w ⟨u.idxOf a, hi⟩ hw
  have selected := markedStates_reads u table ⟨w * u.length + u.idxOf a, valid⟩
  simpa only [List.get_eq_getElem, state, List.getElem_idxOf hi] using selected

/-- Rebuild the lists expected by P3 with the same dense labels. Formula
identifiers on the wire are the original Ty.atom payloads. -/
def expand (u : List Ty) (m root bits : Nat) : Model :=
  let ws := coneMasks m root
  let ids := List.finRange ws.length
  ⟨ws.length, (ws.map (world u)).idxOf (world u root),
   ids.flatMap fun i => ids.filterMap fun j =>
     if maskLe (ws.get i) (ws.get j) then some (i.val, j.val) else none,
   ids.flatMap fun i => u.filterMap fun
     | .atom a => if bits.testBit (ws.get i * m + u.idxOf (.atom a))
                  then some (i.val, a) else none
     | .arr _ _ => none⟩

private theorem flatMap_fin {α : Type} {n m : Nat} (same : n = m)
    (f : Fin n → List α) (g : Fin m → List α) (h : ∀ i, f i = g (i.cast same)) :
    (List.finRange n).flatMap f = (List.finRange m).flatMap g := by
  subst m
  exact List.flatMap_congr fun i _ => h i

private theorem filterMap_fin {α : Type} {n m : Nat} (same : n = m)
    (f : Fin n → Option α) (g : Fin m → Option α) (h : ∀ i, f i = g (i.cast same)) :
    (List.finRange n).filterMap f = (List.finRange m).filterMap g := by
  subst m
  exact List.filterMap_congr fun i _ => h i

private theorem expand_canonical (u Γ : List Ty) (table : List Entry) (unique : u.Nodup) :
    expand u u.length (mask u Γ) (markedStates u table) =
      canonical u (project u Γ) table := by
  rw [canonical, ← cone_order u Γ unique, ← decode_mask]
  unfold expand
  simp only [List.length_map]
  congr 1
  · simp only [numberedEdges, List.get_eq_getElem, List.getElem_map]
    refine flatMap_fin (List.length_map _).symm _ _ ?_
    intro i
    refine filterMap_fin (List.length_map _).symm _ _ ?_
    intro j
    simp only [Fin.val_cast]
    have same := maskLe_world u _ _ unique
      (cone_mask_bound (List.getElem_mem i.isLt))
      (cone_mask_bound (List.getElem_mem j.isLt))
    have eq := Bool.eq_iff_iff.mpr (same.trans subsetB_iff.symm)
    simp only [eq]
  · simp only [numberedAtoms, List.get_eq_getElem, List.getElem_map]
    refine flatMap_fin (List.length_map _).symm _ _ ?_
    intro i
    apply List.filterMap_congr
    intro t ht
    simp only [Fin.val_cast]
    cases t with
    | arr a b => rfl
    | atom a =>
      simp only [marked_at u table _ _ (cone_mask_bound (List.getElem_mem i.isLt)) ht]

/-- Decode the observation into the P3 representation. The initial view
contains no relation or atom assertions supplied by the requester. -/
def decode (u : List Ty) (out : Nat) : Option Model :=
  let (tag, data) := out.unpair
  if tag == 1 then
    let (m, view) := data.unpair
    some (expand u m view.unpair.1 view.unpair.2)
  else none

/-- The returned P3 model, including edge and true-atom order, is identical
to the frozen producer's model on every original valid request. -/
theorem decode_negative (Γ : List Ty) (goal : Ty) :
    (P4ModelObservation.negative.eval (TypedSKGoalCodec.encode Γ goal)).map
      (decode (formulas Γ goal)) = Part.some (extract Γ goal) := by
  rw [P4ModelObservation.negative_exact, Part.map_some]
  have distinct : (formulas Γ goal).Nodup := deduplicated _
  cases found : search Γ goal
  · simp only [Bool.false_eq_true, ↓reduceIte, decode, P4ModelObservation.packet,
      Nat.unpair_pair, beq_self_eq_true, expand_canonical _ _ _ distinct]
    simp [extract, found]
  · simp [decode, extract, found, Nat.unpair]

/-- A returned model independently passes P3 checking on the original
context and goal. -/
theorem decode_checked (Γ : List Ty) (goal : Ty) (p : Nat) (model : Model)
    (hr : P4ModelObservation.negative.eval (TypedSKGoalCodec.encode Γ goal) = Part.some p)
    (hm : decode (formulas Γ goal) p = some model) :
    check Γ goal model = .ok () := by
  have eq := decode_negative Γ goal
  rw [hr, Part.map_some, hm, Part.some_inj] at eq
  exact (TypedSKCountermodel.extract_valid Γ goal model eq.symm).1

#print axioms maskLe_world
#print axioms cone_order
#print axioms marked_at
#print axioms decode_negative
#print axioms decode_checked
end D5.S0.Rewriting.P4ConeModel
