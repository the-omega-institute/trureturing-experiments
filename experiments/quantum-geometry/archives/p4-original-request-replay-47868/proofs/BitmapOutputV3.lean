import RoundMarksV5

set_option autoImplicit false
namespace Roadmap45.Discovery
open D5.S0.Rewriting
open TypedSK (Ty)
open TypedSKProofSearch (Entry State Rule)
open P4WorldIndices (markedStates)
open Nat.Partrec (Code)
open TypeFieldSequence (pack)
open private states state_count marked marked_iff rule? sift from D5.S0.Rewriting.TypedSKProofSearch
open private slot_sets markedStates_outside from BitmapRoundCode
open private newEntries from WholeRoundV2
open private state discovered from RoundJobsV3
open private stepMark one from RoundMarksV5
open private card card_value from FormulaDimensions
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd comp pair
  repeatStep from D5.S0.Rewriting.TypedSKRunCode

private def initialized : Scalar := pair arg (pair (lit 0) (comp snd arg))
private def steps : Scalar := comp card (comp snd fst)
private def sweep : Scalar := comp (comp snd snd)
  (comp (repeatStep stepMark) (pair initialized steps))

def bitmap : Code := Scalar.code sweep

private theorem prefixBits (u : List Ty) (old : List Entry) (nd : u.Nodup)
    (closed : ∀ a c, Ty.arr a c ∈ u → a ∈ u)
    (inTable : ∀ e ∈ old, e.1.2 ∈ u)
    (n : Nat) (within : n ≤ (states u).length) :
    ∃ acc, ((Scalar.value stepMark)^[n]) (state u (markedStates u old) 0 (markedStates u old)) =
      state u (markedStates u old) n acc ∧
      ∀ p, acc.testBit p =
        ((markedStates u old).testBit p ||
          (decide (p < n) && ((states u)[p]?.bind (discovered u old)).isSome)) := by
  induction n with
  | zero => exact ⟨_, rfl, by simp⟩
  | succ n ih =>
    obtain ⟨acc, before, bits⟩ := ih (by omega)
    let i : Fin (states u).length := ⟨n,within⟩
    let seen := (discovered u old ((states u).get i)).isSome
    have read : ((states u)[n]?.bind (discovered u old)).isSome = seen := by
      rw [List.getElem?_eq_getElem i.isLt]
      rfl
    have absent : seen = true → acc.testBit n = false := by
      intro on
      rw [bits, show n = i.val from rfl, P4WorldIndices.markedStates_reads]
      change (marked old ((states u).get i) || _) = false
      have h : marked old ((states u).get i) = false := by
        by_contra nn
        have yes : marked old ((states u).get i) = true := Bool.eq_true_of_not_eq_false nn
        change (discovered u old ((states u).get i)).isSome = true at on
        rw [discovered, ite_eq_left yes] at on
        cases on
      rw [h]
      simp
    refine ⟨if seen then acc + 2^n else acc, ?_, ?_⟩
    · rw [Function.iterate_succ_apply', before, one u old nd closed inTable i]
    · intro p
      by_cases same : p = n
      · subst p
        rw [read, decide_eq_true (Nat.lt_succ_self _)]
        cases s : seen with
        | false => simp [bits]
        | true =>
          rw [ite_eq_left rfl, slot_sets _ _ (absent s), Nat.testBit_or, Nat.testBit_two_pow]
          simp
      · have diff : n ≠ p := Ne.symm same
        have lt : p < n+1 ↔ p < n := by omega
        cases s : seen with
        | false => simp [bits, lt]
        | true =>
          rw [ite_eq_left rfl, slot_sets _ _ (absent s), Nat.testBit_or, Nat.testBit_two_pow]
          simp [diff, bits, lt]

theorem bitmap_exact (u : List Ty) (old : List Entry) (nd : u.Nodup)
    (closed : ∀ a c, Ty.arr a c ∈ u → a ∈ u)
    (inTable : ∀ e ∈ old, e.1.2 ∈ u) :
    bitmap.eval (Nat.pair (Nat.pair (pack u) u.length) (markedStates u old)) =
      Part.some (markedStates u (newEntries u old ++ old)) := by
  obtain ⟨acc, path, bits⟩ := prefixBits u old nd closed inTable _ (Nat.le_refl _)
  rw [bitmap, Scalar.correct]
  simp only [sweep, comp, pair, initialized, arg, id_eq, fst, snd, steps, lit, card_value,
    repeatStep, Nat.unpair_pair, ← state_count]
  change Part.some (((Scalar.value stepMark)^[(states u).length])
    (state u (markedStates u old) 0 (markedStates u old))).unpair.2.unpair.2 = _
  rw [path, state, Nat.unpair_pair, Nat.unpair_pair, Part.some_inj]
  apply Nat.eq_of_testBit_eq
  intro p
  rw [bits]
  by_cases valid : p < (states u).length
  · let i : Fin (states u).length := ⟨p,valid⟩
    rw [show p = i.val from rfl, P4WorldIndices.markedStates_reads,
      P4WorldIndices.markedStates_reads, List.getElem?_eq_getElem i.isLt]
    simp only [decide_eq_true i.isLt, Bool.true_and, Option.bind_some]
    let s := (states u).get i
    change (marked old s || (discovered u old s).isSome) = marked (newEntries u old ++ old) s
    have h : marked (newEntries u old) s = (discovered u old s).isSome := by
      apply Bool.eq_iff_iff.mpr
      rw [marked_iff]
      constructor
      · intro present
        obtain ⟨e, he, key⟩ := List.mem_map.mp present
        obtain ⟨t, _, place⟩ := List.mem_filterMap.mp he
        have same : e.1 = t := by
          unfold discovered at place
          split at place
          · cases place
          · obtain ⟨r, _, eq⟩ := Option.map_eq_some_iff.mp place
            rw [← eq]
        have eq : t = s := same.symm.trans key
        rw [← eq, place]
        rfl
      · intro present
        cases place : discovered u old s with
        | none => simp [place] at present
        | some e =>
          have same : e.1 = s := by
            unfold discovered at place
            split at place
            · cases place
            · obtain ⟨r, _, eq⟩ := Option.map_eq_some_iff.mp place
              subst e
              rfl
          exact List.mem_map.mpr ⟨e, List.mem_filterMap.mpr ⟨s, List.get_mem _ _, place⟩, same⟩
    rw [← h]
    simp only [marked, List.any_append, Bool.or_comm]
  · rw [markedStates_outside _ _ _ (Nat.le_of_not_gt valid),
      markedStates_outside _ _ _ (Nat.le_of_not_gt valid)]
    simp [valid]

#print axioms bitmap_exact
end Roadmap45.Discovery
