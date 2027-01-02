import RoundJobsV3

set_option autoImplicit false
namespace Roadmap45.Discovery

open D5.S0.Rewriting
open TypedSK (Ty)
open TypedSKProofSearch (Entry State Rule)
open P4WorldIndices (world numberedRule markedStates)
open Roadmap45.TermTable (job queue key)
open Nat.Partrec (Code)
open TypeFieldSequence (pack)
open private slot_state from BitmapRoundCode
open private build from SlotJobV5
open private state step step_exact discovered stateJobs store from RoundJobsV3
open private states state_count marked rule? sift from D5.S0.Rewriting.TypedSKProofSearch
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd comp pair inc
  dispatch dispatch_value repeatStep from D5.S0.Rewriting.TypedSKRunCode

private theorem nonzero (u : List Ty) (s : State) (r : Rule)
    (h : r ≠ .hyp ∨ s.2 ∈ s.1) : job u (s,r) ≠ 0 := by
  rcases s with ⟨Γ,b⟩
  have live : key (Γ,b) ≠ 0 ∨ TermTable.argument u ((Γ,b),r) ≠ 0 := by
    cases r with
    | hyp =>
      have has : b ∈ Γ := by
        rcases h with no | has
        · exact (no rfl).elim
        · exact has
      cases Γ with
      | nil => simp at has
      | cons a Γ =>
        left
        exact Nat.ne_of_gt ((Nat.pos_of_ne_zero (TypeFieldSequence.pack_nonempty a Γ)).trans_le
          (Nat.left_le_pair _ _))
    | intro =>
      right
      cases b with
      | atom a => exact Nat.ne_of_gt ((by decide : 0 < 1).trans_le (Nat.left_le_pair _ _))
      | arr a b => exact Nat.ne_of_gt ((by decide : 0 < 2).trans_le (Nat.left_le_pair _ _))
    | elim a =>
      right
      exact Nat.ne_of_gt ((by decide : 0 < 3).trans_le (Nat.left_le_pair _ _))
  rcases live with h | h
  · exact Nat.ne_of_gt ((Nat.pos_of_ne_zero h).trans_le (Nat.left_le_pair _ _))
  · exact Nat.ne_of_gt ((Nat.pos_of_ne_zero h).trans_le (Nat.right_le_pair _ _))

private theorem emitted (u : List Ty) (old : List Entry) (nd : u.Nodup)
    (closed : ∀ a c, Ty.arr a c ∈ u → a ∈ u)
    (inTable : ∀ e ∈ old, e.1.2 ∈ u)
    (i : Fin (states u).length) :
    Scalar.value build (slot u (markedStates u old) (i.val/u.length) (i.val%u.length)) =
      maybeJob u ((states u).get i) (rule? u old ((states u).get i)) := by
  have size : i.val < 2 ^ u.length * u.length := state_count u ▸ i.isLt
  have width : 0 < u.length := by
    by_contra hz
    have empty : u.length = 0 := by omega
    simp [empty] at size
  have bound := Nat.div_lt_of_lt_mul (by simpa only [Nat.mul_comm] using size)
  have valid := Nat.mod_lt i.val width
  let goal := u[i.val%u.length]
  have found : goal ∈ u := List.getElem_mem valid
  have num := emit_exact u (markedStates u old) _ goal nd closed bound found
  have j : u.idxOf goal = i.val % u.length := nd.idxOf_getElem _ valid
  rw [j, emitSlot, Scalar.correct, Part.some_inj] at num
  have entry : (states u).get i = (world u (i.val/u.length),goal) := by
    rw [slot_state, List.getElem?_eq_getElem valid]
    rfl
  rw [entry, ← P4WorldIndices.numberedRule_exact u old inTable _ bound]
  exact num

private theorem next (u : List Ty) (old : List Entry) (nd : u.Nodup)
    (closed : ∀ a c, Ty.arr a c ∈ u → a ∈ u)
    (inTable : ∀ e ∈ old, e.1.2 ∈ u)
    (i : Fin (states u).length) (jobs : Nat) :
    Scalar.value step (state u (markedStates u old) i.val jobs) =
      state u (markedStates u old) (i.val+1) (store u jobs (stateJobs u old i.val)) := by
  have positive : 0 < u.length := by
    have size : i.val < 2 ^ u.length * u.length := state_count u ▸ i.isLt
    by_contra hz
    have empty : u.length = 0 := by omega
    simp [empty] at size
  rw [step_exact _ _ _ _ positive, emitted u old nd closed inTable i,
    P4WorldIndices.markedStates_reads, stateJobs, List.getElem?_eq_getElem i.isLt]
  let s := (states u).get i
  change state _ _ _ (if marked old s || maybeJob u s (rule? u old s) == 0
    then jobs else Nat.pair (Nat.pair 1 (maybeJob u s (rule? u old s))) jobs) =
      state _ _ _ (store u jobs (discovered u old s))
  cases h : marked old s with
  | true => simp [discovered, h, store]
  | false =>
    cases r : rule? u old s with
    | none => simp [discovered, h, r, maybeJob, store]
    | some rule =>
      have live : job u (s,rule) ≠ 0 := by
        apply nonzero
        cases rule with
        | hyp =>
          right
          unfold rule? at r
          split at r
          · assumption
          split at r
          · cases r
          obtain ⟨a, _, eq⟩ := Option.map_eq_some_iff.mp r
          cases eq
        | intro => exact Or.inl (by simp)
        | elim a => exact Or.inl (by simp)
      simp [discovered, h, r, maybeJob, store, live]

#print axioms next
end Roadmap45.Discovery
