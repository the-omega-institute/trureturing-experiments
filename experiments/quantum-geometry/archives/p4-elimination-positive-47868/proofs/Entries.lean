import Positive
import FirstMark
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4Positive
open Nat.Partrec (Code)
open TypedSK (Ty Term)
open TypedSKProofSearch (formulas trace search Entry State Rule project)
open P4WorldIndices (markedStates addressedTrace)
open private marked marked_iff sift sift_mem states state_formula saturate discard marked_append rule?
  from D5.S0.Rewriting.TypedSKProofSearch
open private Replayable replay replay_prepend recover recover_complete TableSound from D5.S0.Rewriting.TypedSKProofEvidence
open private numericUpdate update_pending Covers markedStates_outside from BitmapRoundCode
open private firstFrom from FirstMark
open private deduplicated from WorldIndices

private theorem first_entry (u : List Ty) (unique : u.Nodup) (i : Fin (states u).length)
    (fuel r : Nat) (pending : List State) (table : List Entry)
    (domain : ∀ s ∈ pending, s ∈ states u)
    (inTable : ∀ e ∈ table, e.1.2 ∈ u)
    (covers : Covers u pending table) (base : Replayable u table)
    (missing : marked table ((states u).get i) = false)
    (present : marked (saturate u fuel pending table) ((states u).get i) = true) :
    ∃ (j : Nat) (old : List Entry) (todo : List State) (rule : Rule),
      j < fuel ∧
      firstFrom u i.val fuel (markedStates u table) r = Nat.pair (r+j+1) (markedStates u old) ∧
      ((numericUpdate u)^[j]) (markedStates u table) = markedStates u old ∧
      (∀ k ≤ j, (((numericUpdate u)^[k]) (markedStates u table)).testBit i.val = false) ∧
      ((states u).get i, rule) ∈ sift u old todo ∧
      ((states u).get i, rule) ∈ saturate u fuel pending table ∧
      rule? u old ((states u).get i) = some rule ∧
      ∃ prior t, replay u old = some prior ∧ recover u prior ((states u).get i, rule) = some t ∧
        TypedSK.HasType ((states u).get i).1 t ((states u).get i).2 := by
  induction fuel generalizing r pending table with
  | zero =>
    rw [saturate, missing] at present
    cases present
  | succ fuel ih =>
    cases pick : sift u table pending with
    | nil =>
      rw [saturate, pick, missing] at present
      cases present
    | cons e es =>
      let fresh := e :: es
      let next := fresh ++ table
      let rest := discard fresh pending
      have eq : numericUpdate u (markedStates u table) = markedStates u next := by
        rw [update_pending u unique pending table inTable covers, pick]
      have bit : (markedStates u table).testBit i.val = false :=
        (P4WorldIndices.markedStates_reads _ _ _).trans missing
      have remains (n : Nat) (p : List State) (xs : List Entry) : xs ⊆ saturate u n p xs := by
        induction n generalizing p xs with
        | zero => exact fun _ h => h
        | succ n keep =>
          rw [saturate]
          cases sift u xs p with
          | nil => exact fun _ h => h
          | cons head tail => exact fun _ h => keep _ _ (List.mem_append_right _ h)
      rw [saturate, pick] at present ⊢
      rw [firstFrom, eq, P4WorldIndices.markedStates_reads]
      cases found : marked next ((states u).get i) with
      | true =>
        simp only [ite_true]
        have new : ((states u).get i) ∈ fresh.map Prod.fst := by
          rcases marked_append.mp (marked_iff.mp found) with added | old
          · exact added
          · rw [marked_iff.mpr old] at missing
            cases missing
        obtain ⟨⟨s,rule⟩, inFresh, hs⟩ := List.mem_map.mp new
        change s = (states u).get i at hs
        subst s
        have picked : ((states u).get i, rule) ∈ sift u table pending := pick.symm ▸ inFresh
        have choice := (sift_mem picked).2
        obtain ⟨prior, prev, sound, keys⟩ := base
        obtain ⟨term, built, typed⟩ := recover_complete (by rw [keys]) sound _ choice
        refine ⟨0,table,pending,rule,by omega,rfl,rfl,?_,picked,
          remains fuel rest next (List.mem_append_left _ inFresh),choice,prior,term,prev,built,typed⟩
        intro k smaller
        rw [Nat.eq_zero_of_le_zero smaller]
        exact bit
      | false =>
        simp only [Bool.false_eq_true, ite_false]
        have valid : ∀ a ∈ fresh, rule? u table a.1 = some a.2 := fun a ha =>
          (sift_mem (show a ∈ sift u table pending from pick.symm ▸ ha)).2
        have nextTable : ∀ a ∈ next, a.1.2 ∈ u := by
          intro a ha
          rcases List.mem_append.mp ha with added | old
          · have hit : a ∈ sift u table pending := pick.symm ▸ added
            exact state_formula (domain _ (sift_mem hit).1)
          · exact inTable a old
        have nextCovers : Covers u rest next := by
          intro s hs
          rcases covers s hs with waiting | old
          · cases added : marked fresh s with
            | false => exact Or.inl (List.mem_filter.mpr ⟨waiting, by simp [added]⟩)
            | true => exact Or.inr (marked_iff.mpr (marked_append.mpr (Or.inl (marked_iff.mp added))))
          · exact Or.inr (marked_iff.mpr (marked_append.mpr (Or.inr (marked_iff.mp old))))
        obtain ⟨j,old,todo,rule,lt,report,marks,earlier,entry,kept,choice,recovered⟩ :=
          ih (r+1) rest next (fun s hs => domain s (List.mem_filter.mp hs).1)
            nextTable nextCovers (replay_prepend base fresh valid) found present
        refine ⟨j+1,old,todo,rule,by omega,?_,?_,?_,entry,kept,choice,recovered⟩
        · rw [report, show r+1+j+1 = r+(j+1)+1 by omega]
        · rw [Function.iterate_succ_apply, eq, marks]
        · intro k hk
          cases k with
          | zero => exact bit
          | succ k =>
            rw [Function.iterate_succ_apply, eq]
            exact earlier k (by omega)

theorem original_entries (Γ : List Ty) (a : Ty)
    (positive : (markedStates (formulas Γ a) (addressedTrace Γ a)).testBit (root Γ a) = true) :
    let u := formulas Γ a
    let s := (project u Γ, a)
    ∃ (j : Nat) (old : List Entry) (todo : List State) (rule : Rule),
      j < 2^u.length * u.length ∧
      P4FirstMark.original.eval (TypedSKGoalCodec.encode Γ a) =
        Part.some (Nat.pair (j+1) (markedStates u old)) ∧
      ((numericUpdate u)^[j]) 0 = markedStates u old ∧
      (∀ k ≤ j, (((numericUpdate u)^[k]) 0).testBit (root Γ a) = false) ∧
      (s, rule) ∈ sift u old todo ∧ (s,rule) ∈ addressedTrace Γ a ∧
      rule? u old s = some rule ∧
      ∃ prior t, replay u old = some prior ∧ recover u prior (s, rule) = some t ∧
        TypedSK.HasType (project u Γ) t a := by
  intro u s
  have unique : u.Nodup := by unfold u formulas; exact deduplicated _
  obtain ⟨bound, atRoot⟩ := P4RootAddress.root_state Γ a
  let i : Fin (states u).length := ⟨root Γ a, bound⟩
  have same : (states u).get i = s := atRoot
  have mark : marked (saturate u (2^u.length*u.length) (states u) []) ((states u).get i) = true := by
    rw [same]
    exact (original_bit Γ a).symm.trans positive
  obtain ⟨j, old, todo, rule, lt, report, marks, earlier, entry, kept, choice, recovered⟩ :=
    first_entry u unique i (2^u.length*u.length) 0 (states u) [] (fun _ h => h)
      (by simp) (fun _ h => Or.inl h) ⟨[], rfl, by simp [TableSound], rfl⟩
      rfl mark
  have empty : markedStates u [] = 0 := by
    apply Nat.eq_of_testBit_eq
    intro p
    by_cases inside : p < (states u).length
    · exact (P4WorldIndices.markedStates_reads u [] ⟨p, inside⟩).trans (Nat.zero_testBit p).symm
    · exact (markedStates_outside u [] p (Nat.le_of_not_gt inside)).trans
        (Nat.zero_testBit p).symm
  rw [empty, Nat.zero_add] at report
  rw [empty] at marks earlier
  rw [same] at entry kept choice recovered
  refine ⟨j,old,todo,rule,lt,?_,marks,earlier,entry,?_,choice,recovered⟩
  · rw [P4FirstMark.original_first]
    exact congrArg Part.some report
  · rw [P4WorldIndices.addressedTrace_exact]
    exact kept

#print axioms original_entries
end D5.S0.Rewriting.P4Positive
