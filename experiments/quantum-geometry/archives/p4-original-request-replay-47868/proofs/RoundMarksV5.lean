import QueueJoinV3

set_option autoImplicit false
namespace Roadmap45.Discovery

open D5.S0.Rewriting
open TypedSK (Ty)
open TypedSKProofSearch (Entry State Rule)
open P4WorldIndices (markedStates)
open Nat.Partrec (Code)
open TypeFieldSequence (pack)
open private states state_count marked rule? sift from D5.S0.Rewriting.TypedSKProofSearch
open private slot_sets powerOfTwo power_value markedStates_outside from BitmapRoundCode
open private state current index wasMarked at_position f s marks setup from RoundJobsV3
open private bit_value getBit from BitmapRoundCode
open private joined applied from SlotJobV5
open private emitted nonzero from RoundFolding
open private next from RoundFolding
open private store stateJobs discovered from RoundJobsV3
open private newEntries from WholeRoundV2
open private card card_value from FormulaDimensions
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd comp pair inc
  dispatch dispatch_value add add_value repeatStep from D5.S0.Rewriting.TypedSKRunCode

private def update : Scalar :=
  dispatch wasMarked
    (dispatch current (comp snd snd) (add (comp snd snd) (comp powerOfTwo index)))
    (comp snd snd)

private def stepMark : Scalar :=
  pair fst (pair (comp inc index) update)

private theorem one (u : List Ty) (old : List Entry) (nd : u.Nodup)
    (closed : ∀ a c, Ty.arr a c ∈ u → a ∈ u)
    (inTable : ∀ e ∈ old, e.1.2 ∈ u)
    (i : Fin (states u).length) (acc : Nat) :
    Scalar.value stepMark (state u (markedStates u old) i.val acc) =
      state u (markedStates u old) (i.val+1)
        (if (discovered u old ((states u).get i)).isSome then acc + 2 ^ i.val else acc) := by
  have test : (Scalar.value wasMarked (state u (markedStates u old) i.val acc) = 0) ↔
      marked old ((states u).get i) = false := by
    rw [wasMarked, applied, joined]
    simp only [state, index, comp, fst, snd, f,s,marks,setup, Nat.unpair_pair, bit_value,
      P4WorldIndices.markedStates_reads]
    cases marked old ((states u).get i) <;> simp
  have source : Scalar.value current (state u (markedStates u old) i.val acc) =
      maybeJob u ((states u).get i) (rule? u old ((states u).get i)) := by
    have positive : 0 < u.length := by
      have size : i.val < 2 ^ u.length * u.length := state_count u ▸ i.isLt
      by_contra hz
      have empty : u.length = 0 := by omega
      simp [empty] at size
    rw [at_position _ _ _ _ positive, emitted u old nd closed inTable i]
  have p : Scalar.value index (state u (markedStates u old) i.val acc) = i.val := by
    simp [index, comp, state, fst, snd, f]
  have v : Scalar.value update (state u (markedStates u old) i.val acc) =
      if (discovered u old ((states u).get i)).isSome then acc + 2 ^ i.val else acc := by
    rw [update, dispatch_value, if_congr test rfl rfl, dispatch_value, source,
      add_value, applied powerOfTwo, p, power_value]
    have a : Scalar.value (comp snd snd) (state u (markedStates u old) i.val acc) = acc := by
      simp [comp, snd, state]
    rw [a]
    let item := (states u).get i
    change (if marked old item = false then (if maybeJob u item (rule? u old item) = 0 then acc else acc + 2 ^ i.val) else acc) =
      if (discovered u old item).isSome then acc + 2 ^ i.val else acc
    cases h : marked old item with
    | true => simp [discovered, h]
    | false =>
      cases r : rule? u old item with
      | none => simp [discovered, h, r, maybeJob]
      | some rule =>
        have live : TermTable.job u (item,rule) ≠ 0 := by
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
        simp [discovered, h, r, maybeJob, live]
  rw [stepMark, joined, joined, v, applied, p]
  simp only [state, fst, Nat.unpair_pair, inc]

#print axioms one
end Roadmap45.Discovery
