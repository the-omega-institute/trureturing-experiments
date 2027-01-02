import ASTFieldCapacity

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ASTTableCapacity

open D5.S0.Rewriting D5.S0.Rewriting.P4Radix P4Radix.LoadCheck
open Roadmap45.IndexedWindow.Bounded (big dispatchWide)
open private Scalar Scalar.value fst snd lit inc comp pair arg pred dispatch
  dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private bitStep applyArrow mkState flag mode phase count headCode tailCode wrap
  from TypeFieldAST
open private D5.S0.Rewriting.TypeFieldAST.stack D5.S0.Rewriting.TypeFieldAST.push
  from TypeFieldAST
open private pickDispatch from ASTFieldCapacity

local notation "ceiling" => GuardBounds.cap
local notation "stk" => D5.S0.Rewriting.TypeFieldAST.stack
local notation "pushAST" => D5.S0.Rewriting.TypeFieldAST.push

private theorem rightPath {x : Nat} (full : x < ceiling) : Hit ceiling (comp snd snd) x :=
  right (s full) (subR full)

private theorem makeState {x : Nat} {n : Nat} {u v : Scalar} (full : x < ceiling) (hn : n < ceiling)
    (hU : Hit ceiling u x) (hV : Hit ceiling v x) :
    Hit ceiling (mkState n u v) x :=
  both (constHit full (by decide +kernel)) (both (both (constHit full hn) hU) hV)

private theorem phasePred {x : Nat} {p : Scalar} (ran : Hit ceiling p x)
    (limit : Scalar.value p x ≤ 4) : Hit ceiling (comp pred p) x :=
  chain ran (smallPred (limit.trans_lt (by decide)))

private theorem flagChoose {x : Nat} {u v : Scalar} (room : B 1024 x)
    (flags : B 512 x.unpair.1)
    (localRun : Hit ceiling (if x.unpair.1 = 0 then u else v) x)
    (localRoom : B 512 (Scalar.value (if x.unpair.1 = 0 then u else v) x)) :
    Hit ceiling (dispatch flag u v) x :=
  pickDispatch room (f (big enoughCap room)) flags localRun localRoom

private def bitOperand (b p u st : Nat) : Nat :=
  Nat.pair b (Nat.pair (Nat.pair p u) st)

private theorem dispatchGate {x : Nat} {g u v : Scalar} (room : B 1024 x)
    (tested : Hit ceiling g x) (flagWidth : B 512 (Scalar.value g x))
    (size : B 512 (Scalar.value (dispatch g u v) x))
    (left : Scalar.value g x = 0 → Hit ceiling u x)
    (right : Scalar.value g x ≠ 0 → Hit ceiling v x) :
    Hit ceiling (dispatch g u v) x := by
  apply dispatchWide enoughCap room tested flagWidth
  · intro h
    exact ⟨left h, by simpa only [dispatch_value, ite_eq_left h] using size⟩
  · intro h
    exact ⟨right h, by simpa only [dispatch_value, ite_eq_right h] using size⟩

private def mode0 := dispatch flag (lit 0) (mkState 1 (lit 0) (lit 0))
private def mode1 := dispatch flag (mkState 2 (lit 0) stk) (lit 0)
private def mode2 := dispatch flag (mkState 3 (lit 0) stk) (lit 0)
private def mode3 := dispatch flag (mkState 4 (lit 0) stk) applyArrow
private def mode4 := dispatch flag (mkState 1 (lit 0) (pushAST (wrap 0 count) stk)) (mkState 4 (comp inc count) stk)

private def pm := comp pred phase
private def qm := comp pred pm
private def rm := comp pred qm

private def selectMode (p : Nat) : Scalar :=
  if p = 0 then mode0 else if p = 1 then mode1 else if p = 2 then mode2 else if p = 3 then mode3 else mode4

private theorem bitsCore {x p : Nat} (room : B 1024 x) (hP : p ≤ 4)
    (eP : Scalar.value phase x = p)
    (core : Hit ceiling (selectMode p) x) (allWidth : B 512 (Scalar.value bitStep x)) :
    Hit ceiling bitStep x := by
  have eQ : Scalar.value pm x = p - 1 := by simp only [pm, comp, pred, eP]
  have eR : Scalar.value qm x = p - 1 - 1 := by simp only [qm, comp, pred, eQ]
  have eS : Scalar.value rm x = p - 1 - 1 - 1 := by simp only [rm, comp, pred, eR]
  have full := big enoughCap room
  have m := left (s full) (subR full)
  have ph : Hit ceiling phase x := left m (subL (subR full))
  have ph1 : Hit ceiling pm x := phasePred ph (by rw [eP]; exact hP)
  have ph2 : Hit ceiling qm x := phasePred ph1 (by rw [eQ]; omega)
  have ph3 : Hit ceiling rm x := phasePred ph2 (by rw [eR]; omega)
  have go {g u v : Scalar} (ran : Hit ceiling g x) (width : Scalar.value g x ≤ 4)
      (bound : B 512 (Scalar.value (dispatch g u v) x))
      (left : Scalar.value g x = 0 → Hit ceiling u x)
      (right : Scalar.value g x ≠ 0 → Hit ceiling v x) :
      Hit ceiling (dispatch g u v) x :=
    dispatchGate room ran (width.trans_lt (by decide)) bound left right
  have whole : bitStep = dispatch phase mode0 (dispatch pm mode1 (dispatch qm mode2 (dispatch rm mode3 mode4))) := rfl
  rw [whole] at allWidth ⊢
  apply go ph (by rw [eP]; exact hP) allWidth
  · intro h
    have eq : p = 0 := eP.symm.trans h
    simpa only [selectMode, ite_eq_left eq] using core
  · intro h
    have np : p ≠ 0 := by rwa [eP] at h
    have tailFit := allWidth
    rw [dispatch_value phase, ite_eq_right h] at tailFit
    apply go ph1 (by rw [eQ]; omega) tailFit
    · intro one
      have eq : p = 1 := by rw [eQ] at one; omega
      simpa only [selectMode, ite_eq_right np, ite_eq_left eq] using core
    · intro notOne
      have qn : p ≠ 1 := by rw [eQ] at notOne; omega
      have tailFit := tailFit
      rw [dispatch_value pm, ite_eq_right notOne] at tailFit
      apply go ph2 (by rw [eR]; omega) tailFit
      · intro two
        have eq : p = 2 := by rw [eR] at two; omega
        simpa only [selectMode, ite_eq_right np, ite_eq_right qn, ite_eq_left eq] using core
      · intro notTwo
        have qn2 : p ≠ 2 := by rw [eR] at notTwo; omega
        have tailFit := tailFit
        rw [dispatch_value qm, ite_eq_right notTwo] at tailFit
        apply go ph3 (by rw [eS]; omega) tailFit
        · intro three
          have eq : p = 3 := by rw [eS] at three; omega
          simpa only [selectMode, ite_eq_right np, ite_eq_right qn, ite_eq_right qn2, ite_eq_left eq] using core
        · intro notThree
          have qn3 : p ≠ 3 := by rw [eS] at notThree; omega
          simpa only [selectMode, ite_eq_right np, ite_eq_right qn, ite_eq_right qn2, ite_eq_right qn3] using core

#print axioms bitsCore
end Roadmap45.ASTTableCapacity
