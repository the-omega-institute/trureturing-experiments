import SharedSaturationIngress
import D5.S0.Rewriting.TypedSKProofEvidence
import D5.S0.Rewriting.TypedSKProofWire
import D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateEquivalence
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4Positive
open Nat.Partrec (Code)
open TypedSK (Ty Term)
open TypedSKProofSearch (formulas trace search Entry State)
open TypedSKGoalCodec (encode)
open TypedSKProofEvidence (extractTerm extract extract_valid)
open private use payload rootPosition size stateCount from SharedSaturationIngress
open private packSweep columns_exact from CompactSaturation
open private numericUpdate getBit bit_value update_pending Covers from BitmapRoundCode
open private marked marked_iff sift sift_mem states state_formula saturate discard marked_append
  from D5.S0.Rewriting.TypedSKProofSearch
open private deduplicated from WorldIndices
open private Scalar Scalar.code Scalar.value Scalar.correct
  from D5.S0.Rewriting.TypedSKRunCode
open TypedSKProofAcceptance (Evidence)
open TypedSKExecutableAcceptance (accept)
open TypedSKProofSearch (project)
open P4WorldIndices (mask markedStates addressedTrace)
open P4SharedSaturationIngress (prepare decision)
open P4CompactSaturation (bitmap settle)
open D5.S0.Computability.WordNetwork (run Tape)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance
  (Request initial table observation)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateEquivalence
  (firstBudget first_budget_spec)

def root (Γ : List Ty) (a : Ty) : Nat :=
  let u := formulas Γ a
  mask u Γ * u.length + u.idxOf a

/-- The actual pair handed to getBit inside the shared decision. -/
def pairInput : Code :=
  .comp (.pair (.comp settle payload) rootPosition) prepare

theorem decision_reads (raw : Nat) :
    decision.eval raw = (pairInput.eval raw).bind (fun x => (Scalar.code getBit).eval x) := by
  have useComp (a b : Code) (x : Nat) :
      (Code.comp a b).eval x = (b.eval x).bind (fun y => a.eval y) := rfl
  simp only [decision, use, pairInput, useComp, Part.bind_assoc]

theorem exact_original (Γ : List Ty) (a : Ty) :
    pairInput.eval (encode Γ a) =
      Part.some (Nat.pair (markedStates (formulas Γ a) (addressedTrace Γ a)) (root Γ a)) := by
  have bits := P4CompactSaturation.original_bitmap Γ a
  have useComp (a b : Code) (x : Nat) :
      (Code.comp a b).eval x = (b.eval x).bind (fun y => a.eval y) := rfl
  have usePair (a b : Code) (x : Nat) :
      (Code.pair a b).eval x = (a.eval x).bind (fun y => (b.eval x).map (Nat.pair y)) := by
    simp only [Code.eval.eq_5, Seq.seq, Part.map_eq_map, Part.bind_map]
  simp only [bitmap, packSweep, useComp, usePair, columns_exact, Code.eval.eq_3, Code.eval.eq_4, PFun.coe_val,
      Part.bind_some, Part.map_some, Nat.unpair_pair, TypeASTTableIndexed.reader_formulas] at bits
  have useComp (a b : Code) (x : Nat) :
      (Code.comp a b).eval x = (b.eval x).bind (fun y => a.eval y) := rfl
  have usePair (a b : Code) (x : Nat) :
      (Code.pair a b).eval x = (a.eval x).bind (fun y => (b.eval x).map (Nat.pair y)) := by
    simp only [Code.eval.eq_5, Seq.seq, Part.map_eq_map, Part.bind_map]
  simp only [pairInput, payload, rootPosition, size, stateCount, useComp, usePair,
    P4SharedSaturationIngress.prepares, Part.bind_some, Part.map_some, Code.eval.eq_3, Code.eval.eq_4, PFun.coe_val,
    Nat.unpair_pair, bits, P4WorldIndices.addressedTrace_exact, root]

theorem original_bit (Γ : List Ty) (a : Ty) :
    (markedStates (formulas Γ a) (addressedTrace Γ a)).testBit (root Γ a) =
      search Γ a := by
  obtain ⟨inside, atRoot⟩ := P4RootAddress.root_state Γ a
  let i : Fin (states (formulas Γ a)).length := ⟨root Γ a, inside⟩
  change (markedStates _ _).testBit i.val = _
  rw [P4WorldIndices.markedStates_reads, P4WorldIndices.addressedTrace_exact]
  change marked _ ((states (formulas Γ a))[root Γ a]) = _
  unfold root
  rw [atRoot]
  rfl

theorem from_decision (Γ : List Ty) (a : Ty) (k : Nat)
    (positive : decision.evaln k (encode Γ a) = some 1) :
    (markedStates (formulas Γ a) (addressedTrace Γ a)).testBit (root Γ a) = true := by
  have seen := Code.evaln_sound (show 1 ∈ decision.evaln k (encode Γ a) by rw [positive]; rfl)
  rw [decision_reads, exact_original, Part.bind_some, P4AddressCode.getBit_eval,
    Part.mem_some_iff] at seen
  split at seen
  · assumption
  · cases seen

theorem extracted_term (Γ : List Ty) (a : Ty) (t : Term) (e : Evidence)
    (found : extract Γ a = some (t,e)) : extractTerm Γ a = some t := by
  cases result : extractTerm Γ a with
  | none =>
    rw [extract, Option.pbind_none' result] at found
    cases found
  | some u =>
    rw [extract, Option.pbind_some' result] at found
    obtain ⟨ev,_,same⟩ := Option.map_eq_some_iff.mp found
    exact congrArg some (congrArg Prod.fst same)

theorem marked_extraction (Γ : List Ty) (a : Ty) :
    (markedStates (formulas Γ a) (addressedTrace Γ a)).testBit (root Γ a) = true ↔
    ∃ (t : Term) (e : Evidence), extract Γ a = some (t,e) ∧
      extractTerm Γ a = some t ∧ TypedSK.HasType Γ t a ∧ accept Γ t a e = .ok () := by
  rw [original_bit]
  constructor
  · intro yes
    obtain ⟨⟨t,e⟩, found⟩ := (TypedSKProofEvidence.extract_iff_search Γ a).mpr yes
    have got := extracted_term _ _ _ _ found
    exact ⟨t, e, found, got, TypedSKProofEvidence.extractTerm_typed _ _ _ got,
      (extract_valid Γ a t e found).1⟩
  · rintro ⟨t, e, _, got, _, _⟩
    exact (TypedSKProofEvidence.extractTerm_iff_search Γ a).mp ⟨t, got⟩

theorem exact_replay (raw : Nat) (Γ : List Ty) (a : Ty) (k : Nat)
    (decoded : TypedSKGoalCodec.decode raw = some (Γ,a))
    (positive : decision.evaln k raw = some 1) :
    ∃ (t : Term) (e : Evidence) (wire : Nat) (tape : Tape),
      extractTerm Γ a = some t ∧ extract Γ a = some (t,e) ∧
      TypedSK.HasType Γ t a ∧ accept Γ t a e = .ok () ∧
      TypedSKProofWire.decode Γ a wire = some (t,e) ∧
      (∀ n < firstBudget ⟨Γ,t,a,e⟩, run table n (initial ⟨Γ,t,a,e⟩) = none) ∧
      run table (firstBudget ⟨Γ,t,a,e⟩) (initial ⟨Γ,t,a,e⟩) = some (.inr (true,tape)) ∧
      observation tape = some (.ok ()) := by
  rw [(TypedSKGoalCodec.decode_exact raw Γ a).mp decoded] at positive
  have bit := from_decision Γ a k positive
  obtain ⟨t, e, got, term, typed, accepted⟩ := (marked_extraction Γ a).mp bit
  let r : Request := ⟨Γ,t,a,e⟩
  obtain ⟨early, tape, halted, _, observed⟩ := first_budget_spec r
  change observation tape = some (accept Γ t a e) at observed
  rw [accepted] at observed
  exact ⟨t, e, TypedSKProofWire.encode Γ a t e, tape, term, got, typed, accepted,
    (TypedSKProofWire.decode_exact Γ a _ t e).mpr rfl, early, halted, observed⟩

#print axioms exact_original
#print axioms marked_extraction
#print axioms exact_replay
end D5.S0.Rewriting.P4Positive
