import BoundedTrajectoryWire
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open P4Radix.LoadCheck
open IndexedWindow.Bounded (enough big low tinyChoice)
open private Scalar Scalar.value fst snd arg lit inc pred pair comp
  repeatStep below sub sub_value divide divideStep divide_value below_value from D5.S0.Rewriting.TypedSKRunCode
open private branch from Branch06
open private half parity getBit half_value bit_value from BitmapRoundCode
open private projection from BoundedMove

private theorem divide_step {k x : Nat} (boundK : 2^2049+32 ≤ k) (hx : x < 16) :
    Hit k (divideStep 2) x := by
  have fit : B 1024 x := by unfold B; omega
  have enoughK : enough k := by unfold enough; omega
  have high := big enoughK fit
  have pre : enough (k-1) := by unfold enough; omega
  have before := big pre fit
  have right := Nat.unpair_right_le x
  have left := Nat.unpair_left_le x
  have ready := chain (s high) (i (right.trans_lt high))
  have initial := both (constHit high (show 2 < k by omega)) ready
  have test : Hit k (sub (lit 2) (comp inc snd)) x := by
    apply chain initial
    simp only [pair, comp, lit, inc, snd]
    apply loopHit _ _ _ (2^2049) _ (by unfold B; decide) (by omega) (by decide) (by omega)
    · intro j hj
      have size : ((Scalar.value pred)^[j]) 2 ≤ 2 := by
        induction j with
        | zero => exact le_rfl
        | succ j ih =>
          rw [Function.iterate_succ_apply']
          exact (Nat.pred_le _).trans (ih (by omega))
      have room : B 1024 (((Scalar.value pred)^[j]) 2) := by unfold B; omega
      have test := (projection (k:=2^2049) le_rfl room arg (idHit (big le_rfl room)) (by simp [arg]; omega)).2
      simp only [Hit, comp, P4Radix.Checker.Wide.evaln_comp_frame, arg, id_eq] at test
      rw [show Nat.Partrec.Code.id.evaln (2^2049) (((Scalar.value pred)^[j]) 2) =
          some (((Scalar.value pred)^[j]) 2) from idHit (big le_rfl room), Option.bind_some] at test
      exact test
    · intro j hj
      have size : ((Scalar.value pred)^[j]) 2 ≤ 2 := by
        induction j with
        | zero => exact le_rfl
        | succ j ih =>
          rw [Function.iterate_succ_apply']
          exact (Nat.pred_le _).trans (ih (by omega))
      unfold B
      omega
  have flag : B 512 (Scalar.value (sub (lit 2) (comp inc snd)) x) := by
    simp only [sub_value, lit, comp, inc, snd, B]
    omega
  have base := both (chain (f high) (i (left.trans_lt high))) (constHit high (by omega : 0 < k))
  have preBase := both (chain (f before) (i (left.trans_lt before))) (constHit before (by unfold enough at pre; omega : 0 < k-1))
  unfold divideStep below
  refine branch enoughK fit test flag base preBase ?_ (fun _ => both (f high) ready)
  intro _
  refine ok (bound fit (show B 1024 _ from ?_)) (cap enoughK 2048 (by decide))
  simp only [pair, comp, inc, fst, lit]
  exact bound (p:=512) (by unfold B; decide) (bound (p:=256) (by unfold B; omega) (by unfold B; decide))

private theorem divide_hit {k x : Nat} (margin : 2^2050 ≤ k) (hx : x ≤ 7) :
    Hit k (divide 2) x := by
  have enoughK : enough k := by unfold enough; omega
  have high := big enoughK (show B 1024 x by unfold B; omega)
  apply chain (both (constHit high (by omega)) (idHit high))
  simp only [pair, lit, arg, id_eq]
  have value (j : Nat) : ((Scalar.value (divideStep 2))^[j]) 0 =
      Nat.pair (j/2) (j%2) := by
    simpa only [divide, comp, repeatStep, pair, lit, arg, id_eq, Nat.unpair_pair] using divide_value 2 rfl j
  have size (j : Nat) (hj : j < x) : ((Scalar.value (divideStep 2))^[j]) 0 < 16 := by
    rw [value]
    have upper : j ≤ 6 := by omega
    interval_cases j <;> decide
  apply loopHit _ _ _ (2^2049+64) _ (by unfold B; decide) (by omega) (by decide) (by omega)
  · intro j hj
    exact divide_step (by omega) (size j hj)
  · intro j hj
    unfold B
    exact (size j hj).trans_le (by decide)

theorem bit_hit {k x j : Nat} (margin : 2^2051 ≤ k) (hx : x ≤ 7) (hj : j ≤ 2) :
    Hit k getBit (Nat.pair x j) := by
  have value (t : Nat) : ((Scalar.value half)^[t]) x ≤ x := by
    induction t with
    | zero => exact le_rfl
    | succ t ih => rw [Function.iterate_succ_apply', half_value]; omega
  have steps : Hit k (repeatStep half) (Nat.pair x j) := by
    apply loopHit _ _ _ (2^2050) _ (by unfold B; omega) (by omega) (by decide) (by omega)
    · intro t ht
      have enoughK := divide_hit (k:=2^2050) le_rfl ((value t).trans hx)
      apply chain enoughK
      rw [divide_value 2 rfl]
      exact f (by
        have size := value t
        exact ok (bound (p:=256) (by unfold B; omega) (by unfold B; omega)) (by decide))
    · intro t ht
      unfold B
      have size := value t
      omega
  apply chain steps
  simp only [repeatStep, Nat.unpair_pair]
  have enoughK := divide_hit (k:=k) (by omega) ((value j).trans hx)
  apply chain enoughK
  rw [divide_value 2 rfl]
  exact s (by
    have size := value j
    exact ok (bound (p:=256) (by unfold B; omega) (by unfold B; omega)) (by omega))

#print axioms bit_hit
end Roadmap45.ReportRoute
