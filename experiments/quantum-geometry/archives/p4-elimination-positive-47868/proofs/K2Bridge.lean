import K2Frame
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
open LoadedCap (bits)
open private read_place from WindowLoad

/-- Only the live moves are outstanding. The final scan is proved separately. -/
abbrev FixedTrace :=
  IndexedAdvances checkingTarget.program 133424 (checkingTarget.initial bits).state
    (initialWindow bits) lastQ finish

private theorem enumerate {p : Program 4008} {n : Nat} {a b : Word} {x y : Window}
    (steps : IndexedAdvances p n a x b y) :
    ∃ (q : Nat → Word) (w : Nat → Window), q 0 = a ∧ w 0 = x ∧
      q n = b ∧ w n = y ∧ ∀ i < n, RandomAccessTape.tick p (q i) (w i) =
        .next (q (i+1)) (w (i+1)) := by
  induction steps with
  | zero q w => exact ⟨fun _ => q, fun _ => w, rfl, rfl, rfl, rfl, fun _ h => (Nat.not_lt_zero _ h).elim⟩
  | @more n a a' b x x' y first _ ih =>
    obtain ⟨q,w,qa,wx,qb,wy,steps⟩ := ih
    let qs : Nat → Word := fun i => Nat.casesOn i a q
    let ws : Nat → Window := fun i => Nat.casesOn i x w
    refine ⟨qs,ws,rfl,rfl,qb,wy,?_⟩
    intro i hi
    cases i with
    | zero => change RandomAccessTape.tick p a x = .next (q 0) (w 0); rw [qa,wx]; exact first
    | succ i => exact steps i (Nat.lt_of_succ_lt_succ hi)

theorem checkerPath (path : FixedTrace) :
    ∃ q w, CheckerPath q w ∧ q 133424 = lastQ ∧ w 133424 = finish := by
  obtain ⟨q,w,startQ,startW,endQ,endW,moves⟩ := enumerate path
  refine ⟨q,w,⟨startQ,startW,moves,?_,?_,?_,?_⟩,endQ,endW⟩
  · rw [endQ,endW]; exact halt
  · rw [endW]; change 5 < endTape.right.length; decide +kernel
  · rw [endW]; exact symbols
  · rw [endW]; exact delimiter

theorem checkedOnly (path : FixedTrace) :
    checkOnly.evaln GuardBounds.cap GuardBounds.subject = some GuardBounds.checkReceipt := by
  obtain ⟨_,_,c,_⟩ := checkerPath path
  exact checked c

theorem physical (path : FixedTrace) :
    (∀ k ≤ 133424, run checkingTarget.program k (checkingTarget.initial bits) = none) ∧
    (∀ extra : Nat, run checkingTarget.program (133425+extra) (checkingTarget.initial bits) =
        some (.inr (true,endTape))) := by
  have h := path.first_halt (initial_valid bits (by decide +kernel)).1 halt
  have init : (initialWindow bits).toTape = (checkingTarget.initial bits).tape :=
    Window.place_exact _ _ _ (by change 0 ≤ 128; decide) (by rw [seed.2.2.1]; decide +kernel)
  rw [init, exactTape] at h
  exact h

theorem numeric (path : FixedTrace) :
    fromOriginal.evaln LoadedCap.cap (LoadedCap.packed 133425) = some 54295536054874008156929192443566173185111140802399545208477538054727750077339153449654334805169127372569697623170416618118302697538787514376715177894578088116160711394504118079821061362190439482756167037214506546846445085137025053243892199623758628127279640178278795391758728220225830033302012405768276049744 := by
  obtain ⟨q,w,c,_,endW⟩ := checkerPath path
  have h := Bounded.k2_numeric_halt 133424 q w true (by decide)
    c.startQ c.startW c.moves c.halt
  rw [endW] at h
  exact h.2.2.2.trans (congrArg some numericFrame)

#print axioms checkerPath
#print axioms checkedOnly
#print axioms physical
#print axioms numeric
end Roadmap45.IndexedWindow.K2Witness
