import IndexedInput
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Rewriting.P4Radix
open TypedSKCodec (Bits)
open TypedSKValueCodec (packInput)
open TypedSKExecutableAcceptance (checkingTarget)
open Roadmap45.RandomAccessTape (Window IndexedAdvances)
open private comp_eval pair_eval right_eval from D5.S0.Rewriting.TypedSKRunCode

def fromOriginal : Nat.Partrec.Code :=
  .comp (replay checkingTarget.program) (.pair load .right)

def initialWindow (bs : Bits) : Window :=
  Window.place (checkingTarget.initial bs).tape 256 128

theorem initial_valid (bs : Bits) (length : bs.length ≤ 64) :
    (initialWindow bs).Invariant ∧ (initialWindow bs).cells.size = 256 := by
  have fit : Six.fits 6 (checkingTarget.initial bs).tape := by
    rw [← Checker.start_match]
    simpa [Six.fits, initial] using length
  refine ⟨Window.place_invariant _ _ _ (by change 0 ≤ 128; decide) ?_, by simp [initialWindow, Window.place]⟩
  simp only [Six.fits] at fit
  omega

theorem fromOriginal_eq (bs : Bits) (fuel : Nat) (length : bs.length ≤ 64) :
    fromOriginal.eval (packInput (bs,fuel)) =
      (replay checkingTarget.program).eval
        (Nat.pair (frame 0 (checkingTarget.initial bs).state.val (initialWindow bs)) fuel) := by
  rw [fromOriginal, comp_eval, pair_eval, load_exact bs fuel length, right_eval]
  simp only [packInput, Nat.unpair_pair, Part.bind_some, Part.map_some, initialWindow]

theorem original_prefix {bs : Bits} {n : Nat} {last : Word} {final : Window}
    (length : bs.length ≤ 64)
    (trace : IndexedAdvances checkingTarget.program n (checkingTarget.initial bs).state
      (initialWindow bs) last final) :
    fromOriginal.eval (packInput (bs,n)) = Part.some (frame 0 last.val final) := by
  obtain ⟨inv,size⟩ := initial_valid bs length
  rw [fromOriginal_eq bs n length]
  exact replay_exact trace inv size

theorem original_halt {bs : Bits} {n : Nat} {last : Word} {final : Window}
    (length : bs.length ≤ 64)
    (trace : IndexedAdvances checkingTarget.program n (checkingTarget.initial bs).state
      (initialWindow bs) last final) (b : Bool)
    (halt : Roadmap45.RandomAccessTape.tick checkingTarget.program last final = .halt b final)
    (extra : Nat) :
    fromOriginal.eval (packInput (bs,n+1+extra)) =
      Part.some (frame (if b then 5 else 4) 0 final) := by
  obtain ⟨inv,size⟩ := initial_valid bs length
  rw [fromOriginal_eq bs _ length]
  exact replay_halt trace inv size b halt extra

#print axioms original_prefix
#print axioms original_halt
end Roadmap45.IndexedWindow
