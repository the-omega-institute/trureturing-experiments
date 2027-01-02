import ReportOrdinal
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open Nat.Partrec (Code)
open P4Radix.LoadCheck (B Hit f s i chain both constHit idHit bound grow widen)
open GuardBounds (cap)
open private Scalar Scalar.code Scalar.value fst snd arg comp pair lit inc sub sub_value repeatStep add add_value
  from D5.S0.Rewriting.TypedSKRunCode
open private powerOfTwo power_value twice twice_value multiplyStep multiply from BitmapRoundCode
open private addBounded from ObservationHit
open private sizeA sizeB dataA dataB cat cat_exact from ProofTermFrames
open private id_at from LoadedCap

local notation "floorK" => (2^4095)

private theorem add_large {k x : Nat} {a b : Scalar} (h : 2^4093 + 2560 ≤ k)
    (ha : Hit k a x) (hb : Hit k b x) (av : Scalar.value a x ≤ 2560) (bv : Scalar.value b x ≤ 2560) :
    Hit k (add a b) x := by
  apply chain (both ha hb)
  simp only [pair]
  have iter (j : Nat) : ((Scalar.value inc)^[j]) (Scalar.value a x) = Scalar.value a x + j := by
    induction j with
    | zero => simp
    | succ j ih => rw [Function.iterate_succ_apply', ih]; rfl
  have core : ∀ j < Scalar.value b x, Hit (2^4093) inc (((Scalar.value inc)^[j]) (Scalar.value a x)) := by
    intro j hj
    rw [iter]
    exact i (by omega)
  have seed : B 900 (Scalar.value a x) := by unfold B; omega
  have iterStep (n fuel : Nat) (hn : n ≤ Scalar.value b x) (budget : 2^4093 + n ≤ fuel) :
      Hit fuel (repeatStep inc) (Nat.pair (Scalar.value a x) n) := by
    induction n generalizing fuel with
    | zero =>
      have fit := bound seed (show B 900 0 by unfold B; decide)
      cases fuel with
      | zero => omega
      | succ fuel =>
        have full : Nat.pair (Scalar.value a x) 0 ≤ fuel := by unfold B at fit; omega
        simp only [Hit, repeatStep, Code.evaln.eq_8, Option.bind_eq_bind, full, Nat.unpaired,
          Nat.unpair_pair, Function.iterate_zero_apply]
        exact idHit (by unfold B at seed; omega)
    | succ n ih =>
      have fit := bound seed (show B 900 (n+1) by unfold B; omega)
      have prev := core n (by omega)
      cases fuel with
      | zero => omega
      | succ fuel =>
        have full : Nat.pair (Scalar.value a x) (n+1) ≤ fuel := by unfold B at fit; omega
        simp only [Hit, repeatStep, Code.evaln.eq_8, Option.bind_eq_bind, full, Nat.unpaired, Nat.unpair_pair]
        change ((Scalar.code (repeatStep inc)).evaln fuel (Nat.pair (Scalar.value a x) n)).bind _ = _
        rw [show (Scalar.code (repeatStep inc)).evaln fuel (Nat.pair (Scalar.value a x) n) = _ from ih _ (by omega) (by omega), Option.bind_some]
        rw [Function.iterate_succ_apply']
        have mid := bound (p:=900) (show B 900 n by unfold B; omega)
          (show B 900 (((Scalar.value inc)^[n]) (Scalar.value a x)) by rw [iter]; unfold B; omega)
        have large := bound (grow seed (by decide : 900 ≤ 1800)) mid
        have argOK : Nat.pair (Scalar.value a x) (Nat.pair n (((Scalar.value inc)^[n]) (Scalar.value a x))) ≤ fuel := by unfold B at large; omega
        have midOK : Nat.pair n (((Scalar.value inc)^[n]) (Scalar.value a x)) ≤ fuel := by unfold B at mid; omega
        simp [repeatStep, Code.evaln.eq_7, Code.evaln.eq_5, argOK, midOK]
        exact widen prev (show 2^4093 ≤ fuel+1 by omega)
  exact iterStep _ _ le_rfl (by omega)

theorem power_at (k n : Nat) (small : n ≤ 9) (margin : 2^4094+9 ≤ k) : Hit k powerOfTwo n := by
  have fit : n < k := by omega
  apply chain (both (constHit fit (by omega)) (idHit fit))
  simp only [pair, lit, arg, id_eq]
  have iter (j : Nat) : ((Scalar.value twice)^[j]) 1 = 2 ^ j := by
    induction j with
    | zero => rfl
    | succ j ih => rw [Function.iterate_succ_apply', twice_value, ih, pow_succ, Nat.mul_comm]
  have smallAt (j : Nat) (hj : j < n) : ((Scalar.value twice)^[j]) 1 ≤ 256 := by
    rw [iter]
    exact Nat.pow_le_pow_right (by decide) (show j ≤ 8 by omega)
  apply P4Radix.LoadCheck.loopHit _ _ _ (2^4094) _ (by unfold B; decide) (by omega) (by decide) (by omega)
  · intro j hj
    have h := smallAt j hj
    have full : ((Scalar.value twice)^[j]) 1 < 2^4094 := by omega
    exact add_large (by decide +kernel) (idHit full)
      (idHit full) (by simp only [arg, id_eq]; omega) (by simp only [arg, id_eq]; omega)
  · intro j hj
    have h := smallAt j hj
    unfold B
    omega

private theorem multiply_step (a j : Nat) (size : a ≤ 64) (i : j ≤ 512) (h : a*j ≤ 2560) :
    Hit floorK multiplyStep (Nat.pair a (Nat.pair j (a*j))) := by
  let x := Nat.pair a (Nat.pair j (a*j))
  have pairSize : B 256 (Nat.pair j (a*j)) := bound (p:=128) (by unfold B; omega) (by unfold B; omega)
  have full : x < floorK := grow (bound (p:=256) (by unfold B; omega) pairSize) (by decide : 512 ≤ 4095)
  have right := (Nat.unpair_right_le x).trans_lt full
  exact add_large (by decide +kernel) (f full) (chain (s full) (s right))
    (by simp only [fst,Nat.unpair_pair]; omega) (by simp only [comp, snd,Nat.unpair_pair]; omega)

private theorem multiply_at (a j k : Nat) (size : a ≤ 64) (i : j ≤ 512)
    (h : a*j ≤ 2560) (fuel : floorK + j ≤ k) :
    (Scalar.code multiply).evaln k (Nat.pair a j) = some (a*j) := by
  induction j generalizing k with
  | zero =>
    have start := bound (p:=128) (by unfold B; omega : B 128 a) (by unfold B; decide : B 128 0)
    have base : Nat.pair a 0 < k := by unfold B at start; omega
    cases k with
    | zero => omega
    | succ k =>
      have ok : Nat.pair a 0 ≤ k := by omega
      have first : a ≤ k := by omega
      simp only [multiply, Code.evaln.eq_8, Nat.unpaired, Nat.unpair_pair]
      simp [ok]
      exact constHit (Nat.lt_succ_iff.mpr first) (by omega : 0 < k+1)
  | succ j ih =>
    have previous : a*j ≤ 2560 := by rw [Nat.mul_succ] at h; omega
    have next := multiply_step a j size (by omega) previous
    have first : B 256 (Nat.pair a (j+1)) := bound (p:=128) (by unfold B; omega) (by unfold B; omega)
    cases k with
    | zero => omega
    | succ k =>
      have ok : Nat.pair a (j+1) ≤ k := by unfold B at first; omega
      have earlier := ih k (by omega) previous (by omega)
      simp only [multiply, Code.evaln.eq_8, Nat.unpaired, Nat.unpair_pair, ok, Option.bind_eq_bind]
      change ((Scalar.code multiply).evaln k (Nat.pair a j)).bind _ = _
      rw [earlier, Option.bind_some]
      have step := widen next (show floorK ≤ k+1 from by omega)
      simp only [Hit, multiplyStep, add_value, fst, snd, comp, Nat.unpair_pair] at step
      rw [Nat.mul_succ, Nat.add_comm (a*j) a]
      exact step

theorem cat_at (m n a b : Nat) (hm : m ≤ 9) (hn : n ≤ 6)
    (ha : a ≤ 256) (hb : b ≤ 64) (product : b*2^m ≤ 2560) :
    Hit cap cat (Nat.pair (Nat.pair m a) (Nat.pair n b)) := by
  let x := Nat.pair (Nat.pair m a) (Nat.pair n b)
  have l : B 256 (Nat.pair m a) := bound (p:=128) (by unfold B; omega) (by unfold B; omega)
  have r : B 256 (Nat.pair n b) := bound (p:=128) (by unfold B; omega) (by unfold B; omega)
  have full : x < cap := grow (bound l r) (by decide : 512 ≤ 4096)
  have left := (Nat.unpair_left_le x).trans_lt full
  have right := (Nat.unpair_right_le x).trans_lt full
  have am : Hit cap sizeA x := chain (f full) (f left)
  have bn : Hit cap sizeB x := chain (s full) (f right)
  have ad : Hit cap dataA x := chain (f full) (s left)
  have bd : Hit cap dataB x := chain (s full) (s right)
  have lengthA : Scalar.value sizeA x = m := by simp only [sizeA,comp,fst,x,Nat.unpair_pair]
  have lengthB : Scalar.value sizeB x = n := by simp only [sizeB,comp,fst,snd,x,Nat.unpair_pair]
  have valA : Scalar.value dataA x = a := by simp only [dataA,comp,fst,snd,x,Nat.unpair_pair]
  have valB : Scalar.value dataB x = b := by simp only [dataB,comp,snd,x,Nat.unpair_pair]
  have enoughK : IndexedWindow.Bounded.enough cap := by unfold IndexedWindow.Bounded.enough; decide +kernel
  apply both (addBounded enoughK am bn (by rw [lengthA]; omega) (by rw [lengthB]; omega))
  have mul : Hit cap (comp multiply (pair dataB (comp powerOfTwo sizeA))) x := by
    apply chain (both bd (chain am (by rw [lengthA]; exact power_at cap _ hm (by decide +kernel))))
    simp only [pair, comp, lengthA, valB, power_value, Hit, multiply, Nat.unpair_pair]
    have exp : 2^m ≤ 512 := Nat.pow_le_pow_right (by decide) hm
    exact multiply_at b (2^m) cap hb exp product (by unfold cap; omega)
  apply add_large (by decide +kernel) mul ad
  · simp only [comp, pair, valB, lengthA, power_value, multiply, Nat.unpair_pair]
    omega
  · rw [valA]
    omega

#print axioms cat_at
end Roadmap45.ReportRoute
