import ReportFinish
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open P4Radix
open P4Radix.LoadCheck (B Hit f s chain both constHit idHit bound grow widen)
open P4Radix.ImportWord (word bit limit positive trim)
open P4WideDigits (subtract shiftIn)
open private Scalar Scalar.value fst snd lit arg comp pair dispatch
  from D5.S0.Rewriting.TypedSKRunCode
open private inv inv_word from WideDigits
open private slide slide_value from Digits
open private wideBits wideDigit rippleWide slideWide from PositiveFrontCapacity

local notation "budget" => GuardBounds.cap

theorem inv_at (d : Nat) (hd : d ≤ 6) (g : Nat → Nat) (small : ∀ i, g i ≤ 1) :
    Hit budget (inv d) (Digits.block d g) := by
  induction d generalizing g with
  | zero =>
    have b := small 0
    have valid : B 1024 (g 0) := b.trans_lt (by decide)
    have enough : IndexedWindow.Bounded.enough budget := by unfold IndexedWindow.Bounded.enough; decide +kernel
    have full := IndexedWindow.Bounded.big enough valid
    change Hit budget (dispatch arg (lit 1) (lit 0)) (g 0)
    apply IndexedWindow.Bounded.dispatchWide enough valid (idHit full) (by
      simp only [arg, id_eq, B]; omega)
    · exact fun _ => ⟨constHit full (by decide +kernel), by simp [lit, B]⟩
    · exact fun _ => ⟨constHit full (by decide +kernel), by simp [lit, B]⟩
  | succ d ih =>
    have input : Digits.block (d+1) g < budget :=
      grow (wideDigit _ (by omega) _ small) (by decide : 128 ≤ 4096)
    rw [inv, Digits.block]
    apply both
    · apply chain (f (by simpa only [Digits.block] using input))
      simp only [fst, Nat.unpair_pair]
      exact ih (by omega) _ small
    · apply chain (s (by simpa only [Digits.block] using input))
      simp only [snd, Nat.unpair_pair]
      exact ih (by omega) _ (fun i => small (2^d+i))

theorem subtract_at (d x y : Nat) (hd : d ≤ 6) :
    Hit budget (subtract d) (Nat.pair (word d x) (word d y)) := by
  have fX := wideBits d (by omega) x
  have fY := wideBits d (by omega) y
  have input : Nat.pair (word d x) (word d y) < budget :=
    grow (bound fX fY) (by decide : 256 ≤ 4096)
  have invY : Hit budget (inv d) (word d y) :=
    inv_at d hd (bit y) (fun i => Nat.le_of_lt_succ (Nat.mod_lt _ (by decide)))
  have takeY := chain (s input) (show Hit budget (inv d) (Scalar.value snd (Nat.pair (word d x) (word d y))) by
    simpa only [snd, Nat.unpair_pair] using invY)
  apply chain (both (f input) (both takeY (constHit input (by decide +kernel))))
  simp only [pair, comp, fst, snd, lit, Nat.unpair_pair]
  have fit := Nat.mod_lt y (positive d)
  rw [← trim d y, inv_word _ _ fit, ← trim d x]
  exact widen (rippleWide d _ _ _ (by omega) (Nat.mod_lt _ (positive d)) (by omega) le_rfl)
    (by decide +kernel)

theorem shift_at (d b x : Nat) (hd : d ≤ 6) (hb : b ≤ 1) :
    Hit budget (shiftIn d) (Nat.pair b (word d x)) := by
  have work : Hit budget (slide d) (Nat.pair b (word d x)) :=
    widen (slideWide d (by omega) b hb (bit x) (fun _ => Nat.le_of_lt_succ (Nat.mod_lt _ (by decide))))
      (by decide +kernel)
  apply chain work
  apply f
  simp only [word, slide_value]
  have limit : ∀ i, P4Radix.Digits.place b (bit x) i ≤ 1 := by
    intro i
    cases i with
    | zero => exact hb
    | succ i => exact Nat.le_of_lt_succ (Nat.mod_lt _ (by decide))
  have value := wideDigit d (by omega) (P4Radix.Digits.place b (bit x)) limit
  exact grow (bound value (show B 128 (bit x (2^d-1)) from
    (Nat.mod_lt _ (by decide : 0 < 2)).trans_le (by decide))) (by decide : 256 ≤ 4096)

#print axioms subtract_at
#print axioms shift_at
end Roadmap45.ReportRoute
