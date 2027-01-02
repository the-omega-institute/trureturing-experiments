import K2Row
import IndexedWindow
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.K2Witness
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open TypedSKExecutableAcceptance (checkingTarget)
open P4PreparedEliminationRoot (A Γ root)
open TypedSKCodec (encodeResult encodeInput)
open RandomAccessTape (Window IndexedAdvances)
open D5.S0.Rewriting.P4Radix
open LoadedCap (bits)
open private read_place from WindowLoad

def endTape : Tape := ⟨[3, 0], [2, 1, 1, 1, 1, 3, 3, 3, 3, 3, 3, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 2, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 3, 3] ++ List.replicate 68 0⟩
def finish : Window := Window.place endTape 256 128
def lastQ : Word := 2833

theorem seed : bits = encodeInput Γ root ∧
    (checkingTarget.initial bits).state = 0 ∧
    (checkingTarget.initial bits).tape = ⟨[], [2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 2, 1, 2, 1, 1, 2, 1, 1, 2, 1, 2]⟩ ∧
    (initialWindow bits).pos = 128 ∧ (initialWindow bits).cells.size = 256 ∧
    GuardBounds.subject = 524590384588086760116186038331 := by
  refine ⟨rfl, ?_, rfl, rfl, ?_, by decide +kernel⟩
  · apply Fin.ext
    change TypedSKCheckNetwork.network.start.val = 0
    rw [TypedSKCheckNetwork.compact_start]
    rfl
  · exact (initial_valid bits (by decide +kernel)).2

theorem exactTape : finish.toTape = endTape :=
  Window.place_exact _ _ _ (by decide +kernel) (by decide +kernel)

private theorem prefixValid : ∀ w ∈ ([2, 1, 1, 1, 1, 3, 3, 3, 3, 3, 3, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 2, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 3, 3] : List Word), w.val < 4 := by simp [List.mem_cons]

theorem validEnd : finish.Invariant ∧ finish.cells.size = 256 ∧ Alphabet finish := by
  refine ⟨Window.place_invariant _ _ _ (by decide +kernel) (by decide +kernel),
    by simp [finish, Window.place], ?_⟩
  have valid : endTape.Valid := by
    constructor
    · change ∀ w ∈ ([3,0] : List Word), w.val < 4
      simp [List.mem_cons]
    · intro w hw
      unfold endTape at hw
      rw [List.mem_append] at hw
      rcases hw with hw | hw
      · exact prefixValid w hw
      · rw [List.mem_replicate] at hw
        rw [hw.2]
        decide
  intro i
  by_cases inside : i < 256
  · unfold finish
    rw [read_place _ _ _ _ inside]
    split
    · cases h : endTape.left[128-(i+1)]? with
      | none => decide
      | some s => exact valid.1 _ (List.mem_of_getElem? h)
    · cases h : endTape.right[i-128]? with
      | none => decide
      | some s => exact valid.2 _ (List.mem_of_getElem? h)
  · simp [finish, Window.read, Window.place, inside]

theorem atRight (i : Nat) (small : i < 128) :
    finish.read (finish.pos+i) = endTape.right[i]?.getD 0 := by
  change (Window.place endTape 256 128).read (128+i) = _
  rw [read_place _ _ _ _ (by omega), ite_eq_right (by omega), Nat.add_sub_cancel_left]

theorem symbols : ∀ j : Fin (encodeResult (.accepted A)).length,
    finish.read (finish.pos+j.val) = bitWord (encodeResult (.accepted A))[j.val] := by
  have h : ∀ j : Fin (encodeResult (.accepted A)).length,
      endTape.right[j.val]?.getD 0 = bitWord (encodeResult (.accepted A))[j.val] := by decide +kernel
  have length : (encodeResult (.accepted A)).length = 5 := by decide +kernel
  intro j
  rw [atRight _ (by have := j.isLt; omega)]
  exact h j

theorem delimiter : finish.read (finish.pos+5) = 3 := by
  rw [atRight _ (by decide)]
  decide +kernel

private theorem haltAt (p : Program 4008) (w : Window) (s : w.scan = 2)
    (h : p.rom[2833][2] = .halt true) : RandomAccessTape.tick p 2833 w = .halt true w := by
  rw [RandomAccessTape.tick, dite_eq_left (by decide : (2833 : Word).val < 4008),
    dite_eq_left (by rw [s]; decide : w.scan.val < 4)]
  simp only [s]
  change (match p.rom[2833][2] with
      | .halt b => RandomAccessTape.WindowOutcome.halt b w
      | .move a d next => if w.Room d then .next ⟨next.val, Nat.lt_of_lt_of_le next.isLt p.fits⟩
        (w.move a d) else .outsideWindow) = _
  rw [h]

theorem halt : RandomAccessTape.tick checkingTarget.program lastQ finish = .halt true finish := by
  have scan : finish.scan = 2 := by
    rw [Window.scan, ite_eq_right (by change endTape.right.length ≠ 0; decide +kernel)]
    rw [← Nat.add_zero finish.pos, atRight _ (by decide)]
    decide +kernel
  exact haltAt _ _ scan terminalRow

#check Roadmap45.IndexedWindow.frame
theorem observed : observation.evaln GuardBounds.cap (Roadmap45.IndexedWindow.frame 5 0 finish) = some 966 := by
  obtain ⟨inv,size,alpha⟩ := validEnd
  have h := Bounded.observationAtCap finish inv size alpha true (encodeResult (.accepted A))
    (by decide +kernel) (by change 5 < endTape.right.length; decide +kernel) symbols delimiter
  rw [reported_number.1] at h
  exact h

#print axioms seed
#print axioms exactTape
#print axioms halt
#print axioms observed
end Roadmap45.IndexedWindow.K2Witness
