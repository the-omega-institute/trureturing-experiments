import WordArithmetic
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open P4Radix
open P4Radix.LoadCheck (B Hit f s chain both constHit bound grow)
open P4Radix.ImportWord (word bit limit positive trim)
open P4WideDigits (subtract subtract_value shiftIn shift_value)
open private Scalar Scalar.value fst snd lit arg comp pair dispatch
  from D5.S0.Rewriting.TypedSKRunCode
open private trial extended stage select next from RootWord
open private wideBits from PositiveFrontCapacity

local notation "budget" => GuardBounds.cap

private theorem wrap {d x : Nat} (hd : d ≤ 6) : B 128 (word d x) :=
  wideBits d (by omega) x

private theorem step_select (d q t z flag : Nat) (hd : d ≤ 6) (bitFlag : flag ≤ 1) :
    Hit budget (select d)
      (Nat.pair (word d q) (Nat.pair (word d t) (Nat.pair (word d z) flag))) := by
  let a := Nat.pair (word d q) (Nat.pair (word d t) (Nat.pair (word d z) flag))
  have b1 : B 256 (Nat.pair (word d z) flag) :=
    bound (wrap hd) (bitFlag.trans_lt (by decide))
  have b2 : B 512 a.unpair.2 := by
    simp only [a, Nat.unpair_pair]
    exact bound (grow (wrap hd) (by decide)) b1
  have b3 : B 1024 a := by
    simp only [a, Nat.unpair_pair] at b2
    exact bound (grow (wrap hd) (by decide)) b2
  have full : a < budget := grow b3 (by decide : 1024 ≤ 4096)
  have right := (Nat.unpair_right_le a).trans_lt full
  have inner := (Nat.unpair_right_le a.unpair.2).trans_lt right
  have get : Hit budget (comp snd (comp snd snd)) a := chain (chain (s full) (s right)) (s inner)
  have getValue : Scalar.value (comp snd (comp snd snd)) a = flag := by
    simp only [a, comp, snd, Nat.unpair_pair]
  have read := chain (s full) (f right)
  have diff := chain (chain (s full) (s right)) (f inner)
  apply both
  · apply chain (both get (f full))
    simp only [pair, fst, getValue, a, Nat.unpair_pair]
    exact shift_at d flag q hd bitFlag
  · have enough : IndexedWindow.Bounded.enough budget := by unfold IndexedWindow.Bounded.enough; decide +kernel
    refine IndexedWindow.Bounded.dispatchWide enough b3 get (by rw [getValue]; unfold B; omega) ?_ ?_
    · refine fun _ => ⟨read, ?_⟩
      simp only [a, comp, fst, snd, Nat.unpair_pair]
      exact grow (wrap hd) (by decide)
    · refine fun _ => ⟨diff, ?_⟩
      simp only [a, comp, fst, snd, Nat.unpair_pair]
      exact grow (wrap hd) (by decide)

private theorem make_stage (d q r b c : Nat) (hd : d ≤ 6) (hb : b < 2) (hc : c < 2) :
    Hit budget (stage d) (Nat.pair (Nat.pair b c) (Nat.pair (word d q) (word d r))) := by
  let x := Nat.pair (Nat.pair b c) (Nat.pair (word d q) (word d r))
  have first : B 256 (Nat.pair b c) := bound (p:=128) (by unfold B; omega) (by unfold B; omega)
  have other : B 256 (Nat.pair (word d q) (word d r)) := bound (wrap hd) (wrap hd)
  have full : x < budget := grow (bound first other) (by decide : 512 ≤ 4096)
  have l := (Nat.unpair_left_le x).trans_lt full
  have r' := (Nat.unpair_right_le x).trans_lt full
  have getQ := chain (s full) (f r')
  have getR := chain (s full) (s r')
  have hi := chain (f full) (f l)
  have lo := chain (f full) (s l)
  have firstTrial : Hit budget (comp (shiftIn d) (pair (lit 0) (comp fst snd))) x := by
    apply chain (both (constHit full (by decide +kernel)) getQ)
    simp only [pair, comp, lit, fst, snd, x, Nat.unpair_pair]
    exact shift_at d 0 q hd (by decide)
  have trialHit : Hit budget (trial d) x := by
    apply chain (both (constHit full (by decide +kernel)) firstTrial)
    simp only [pair, comp, lit, fst, snd, x, Nat.unpair_pair, shift_value _ _ _ (by decide : 0 < 2)]
    exact shift_at d 1 _ hd le_rfl
  have firstExt : Hit budget (comp (shiftIn d) (pair (comp fst fst) (comp snd snd))) x := by
    apply chain (both hi getR)
    simp only [pair, comp, fst, snd, x, Nat.unpair_pair]
    exact shift_at d b r hd (by omega)
  have extHit : Hit budget (extended d) x := by
    apply chain (both lo firstExt)
    simp only [pair, comp, fst, snd, x, Nat.unpair_pair, shift_value _ _ _ hb]
    exact shift_at d c _ hd (by omega)
  refine both getQ (both extHit ?_)
  apply chain (both extHit trialHit)
  simp only [pair, extended, trial, comp, lit, fst, snd, x, Nat.unpair_pair,
    shift_value _ _ _ hb, shift_value _ _ _ hc, shift_value _ _ _ (by decide : 0 < 2),
    shift_value _ _ _ (by decide : 1 < 2)]
  exact subtract_at d _ _ hd

theorem next_at (d q r b c : Nat) (hd : d ≤ 6) (hb : b < 2) (hc : c < 2) :
    Hit budget (next d) (Nat.pair (Nat.pair b c) (Nat.pair (word d q) (word d r))) := by
  apply chain (make_stage _ _ _ _ _ hd hb hc)
  let a := 2*(2*r+b)+c
  let z := 2*(2*q+0)+1
  have ra := Nat.mod_lt a (positive d)
  have rz := Nat.mod_lt z (positive d)
  simp only [stage, pair, extended, trial, comp, lit, fst, snd, Nat.unpair_pair,
    shift_value _ _ _ hb, shift_value _ _ _ hc, shift_value _ _ _ (by decide : 0 < 2),
    shift_value _ _ _ (by decide : 1 < 2)]
  change Hit budget (select d) (Nat.pair (word d q) (Nat.pair (word d a)
    (Scalar.value (subtract d) (Nat.pair (word d a) (word d z)))))
  rw [← trim d a, ← trim d z, subtract_value _ _ _ ra rz]
  exact step_select _ _ _ _ _ hd (by split <;> decide)

#print axioms next_at
end Roadmap45.ReportRoute
