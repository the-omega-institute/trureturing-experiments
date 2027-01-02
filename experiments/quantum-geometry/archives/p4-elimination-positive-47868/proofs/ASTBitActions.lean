import ASTBitCapacity

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ASTTableCapacity

open D5.S0.Rewriting D5.S0.Rewriting.P4Radix P4Radix.LoadCheck
open Roadmap45.IndexedWindow.Bounded (big)
open private Scalar Scalar.value fst snd lit inc comp pair arg pred dispatch
  dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private bitStep applyArrow mkState flag mode phase count headCode tailCode wrap
  from TypeFieldAST
open private D5.S0.Rewriting.TypeFieldAST.stack D5.S0.Rewriting.TypeFieldAST.push
  from TypeFieldAST
open private dispatchGate bitOperand bitsCore selectMode mode0 mode1 mode2 mode3 mode4 makeState rightPath
  from ASTBitCapacity

local notation "ceiling" => GuardBounds.cap
local notation "stk" => D5.S0.Rewriting.TypeFieldAST.stack
local notation "pushAST" => D5.S0.Rewriting.TypeFieldAST.push

private theorem selectMode_value {x p : Nat} (eP : Scalar.value phase x = p) (bound : p ≤ 4) :
    Scalar.value bitStep x = Scalar.value (selectMode p) x := by
  have eQ : Scalar.value (comp pred phase) x = p - 1 := by simp only [comp, pred, eP]
  have eR : Scalar.value (comp pred (comp pred phase)) x = p - 1 - 1 := by simp only [comp, pred, eP]
  have eS : Scalar.value (comp pred (comp pred (comp pred phase))) x = p - 1 - 1 - 1 := by simp only [comp, pred, eP]
  simp only [bitStep, dispatch_value, eP, eQ, eR, eS, selectMode]
  rcases (show p = 0 ∨ p = 1 ∨ p = 2 ∨ p = 3 ∨ p = 4 by omega) with q|q|q|q|q
  all_goals rw [q]; norm_num [mode0, mode1, mode2, mode3, mode4, dispatch_value]

private theorem headAt {x : Nat} {v : Scalar} (h : Hit ceiling v x)
    (fit : Scalar.value v x < ceiling) : Hit ceiling (headCode v) x :=
  left (right h fit) (subR fit)

private theorem tailAt {x : Nat} {v : Scalar} (h : Hit ceiling v x)
    (fit : Scalar.value v x < ceiling) : Hit ceiling (tailCode v) x :=
  right (right h fit) (subR fit)

private theorem pushAt {x : Nat} {a tail : Scalar} (full : x < ceiling)
    (h : Hit ceiling a x) (t : Hit ceiling tail x) :
    Hit ceiling (pushAST a tail) x :=
  both (constHit full (n:=1) (by decide +kernel)) (both h t)

private theorem checkedArrow {x : Nat} {g h data : Scalar} (room : B 1024 x)
    (gHit : Hit ceiling g x) (gb : B 512 (Scalar.value g x))
    (hHit : Hit ceiling h x) (hb : B 512 (Scalar.value h x)) (body : Hit ceiling data x)
    (out : B 512 (Scalar.value (dispatch g (lit 0) (dispatch h (lit 0) data)) x)) :
    Hit ceiling (dispatch g (lit 0) (dispatch h (lit 0) data)) x := by
  have full := big enoughCap room
  have zero : Hit ceiling (lit 0) x := constHit full (by decide +kernel)
  apply dispatchGate room gHit gb out (fun _ => zero)
  intro nonzero
  rw [dispatch_value g, ite_eq_right nonzero] at out
  exact dispatchGate room hHit hb out (fun _ => zero) (fun _ => body)

private theorem arrowSyntax : applyArrow = dispatch (comp fst stk) (lit 0)
    (dispatch (comp fst (tailCode stk)) (lit 0)
      (mkState 1 (lit 0) (pushAST (wrap 1 (pair (headCode (tailCode stk)) (headCode stk)))
        (tailCode (tailCode stk))))) := rfl

private theorem leftBounded {x : Nat} {v : Scalar} (h : Hit ceiling v x)
    (width : B 512 (Scalar.value v x)) :
    Hit ceiling (comp fst v) x ∧ B 512 (Scalar.value (comp fst v) x) :=
  ⟨left h (ok width (by decide +kernel)), leftB width⟩

private theorem arrowAt {x : Nat} (room : B 1024 x) (stackRoom : B 512 (Scalar.value stk x))
    (output : B 512 (Scalar.value applyArrow x)) :
    Hit ceiling applyArrow x := by
  let tail := tailCode stk
  let arrow := wrap 1 (pair (headCode tail) (headCode stk))
  have full := big enoughCap room
  have sPath : Hit ceiling stk x := rightPath full
  have stackFit := ok stackRoom (by decide +kernel : 2^512 ≤ ceiling)
  have first : Hit ceiling (comp fst stk) x := left sPath stackFit
  have flag : B 512 (Scalar.value (comp fst stk) x) := leftB stackRoom
  have tPath := tailAt sPath stackFit
  have tailRoom : B 512 (Scalar.value tail x) := rightB (rightB stackRoom)
  have tailFit := ok tailRoom (by decide +kernel : 2^512 ≤ ceiling)
  obtain ⟨second, flag2⟩ := leftBounded (v:=tailCode stk) tPath tailRoom
  have data : Hit ceiling arrow x :=
    both (constHit full (by decide +kernel)) (both (headAt tPath tailFit) (headAt sPath stackFit))
  have built : Hit ceiling (mkState 1 (lit 0) (pushAST arrow (tailCode tail))) x :=
    makeState (n:=1) full (by decide +kernel) (constHit full (n:=0) (by decide +kernel))
      (pushAt full data (tailAt tPath tailFit))
  rw [arrowSyntax] at output ⊢
  exact checkedArrow room first flag second flag2 built output

private theorem modeAt {x b p u st : Nat} (room : B 1024 x)
    (shape : x = bitOperand b p u st) (bit : b ≤ 1) (hP : p ≤ 4)
    (stkWidth : B 512 st) (smallCount : u ≤ 20)
    (out : B 512 (Scalar.value (selectMode p) x)) :
    Hit ceiling (selectMode p) x := by
  have full := big enoughCap room
  have actualFlag : Scalar.value flag x = b := by simp only [shape, flag, fst, bitOperand, Nat.unpair_pair]
  have fRun : Hit ceiling flag x := f full
  have fCap : B 512 (Scalar.value flag x) := by rw [actualFlag]; exact bit.trans_lt (by decide)
  have zeros : Hit ceiling (lit 0) x := constHit full (by decide +kernel)
  have stackPath : Hit ceiling stk x := rightPath full
  have cnt : Hit ceiling count x := right (left (s full) (subR full)) (subL (subR full))
  have cntVal : Scalar.value count x = u := by
    simp only [shape, count, mode, comp, fst, snd, bitOperand, Nat.unpair_pair]
  have zeroCase : Hit ceiling mode0 x := by
    have capacity : B 512 (Scalar.value mode0 x) := by
      simp only [mode0, dispatch_value, actualFlag]
      split
      · exact b0 _
      · simp only [mkState, pair, lit, B]
        decide
    exact dispatchGate room fRun fCap capacity (fun _ => zeros)
      (fun _ => makeState full (by decide +kernel) zeros zeros)
  rcases (show p = 0 ∨ p = 1 ∨ p = 2 ∨ p = 3 ∨ p = 4 by omega) with q|q|q|q|q
  · simpa only [selectMode, q, ite_true] using zeroCase
  · simp only [selectMode, q, one_ne_zero, ite_false, ite_true] at out ⊢
    exact dispatchGate room fRun fCap out (fun _ => makeState full (by decide +kernel) zeros stackPath) (fun _ => zeros)
  · simp only [selectMode, q, (by decide : (2 : Nat) ≠ 0), (by decide : (2 : Nat) ≠ 1), ite_false, ite_true] at out ⊢
    exact dispatchGate room fRun fCap out (fun _ => makeState full (by decide +kernel) zeros stackPath) (fun _ => zeros)
  · simp only [selectMode, q, (by decide : (3 : Nat) ≠ 0), (by decide : (3 : Nat) ≠ 1),
      (by decide : (3 : Nat) ≠ 2), ite_false, ite_true] at out ⊢
    apply dispatchGate room fRun fCap out (fun _ => makeState full (by decide +kernel) zeros stackPath)
    intro nonzero
    have stBound : B 512 (Scalar.value stk x) := by
      simp only [shape, D5.S0.Rewriting.TypeFieldAST.stack, comp, snd, bitOperand, Nat.unpair_pair]
      exact stkWidth
    have ar : B 512 (Scalar.value applyArrow x) := by
      simpa only [mode3, dispatch_value, ite_eq_right nonzero] using out
    exact arrowAt room stBound ar
  · simp only [selectMode, q, (by decide : (4 : Nat) ≠ 0), (by decide : (4 : Nat) ≠ 1),
      (by decide : (4 : Nat) ≠ 2), (by decide : (4 : Nat) ≠ 3), ite_false] at out ⊢
    apply dispatchGate room fRun fCap out
    · intro _
      exact makeState full (by decide +kernel) zeros (pushAt full (both zeros cnt) stackPath)
    · intro _
      have done : Scalar.value count x < ceiling := by rw [cntVal]; exact smallCount.trans_lt (by decide +kernel)
      exact makeState full (by decide +kernel) (chain cnt (i done)) stackPath

theorem bitStepHit {b p u st : Nat} (hb : b ≤ 1) (hp : p ≤ 4) (hu : u ≤ 20)
    (stBound : B 512 st) (room : B 1024 (bitOperand b p u st))
    (out : B 512 (Scalar.value bitStep (bitOperand b p u st))) :
    Hit ceiling bitStep (bitOperand b p u st) := by
  have phaseEq : Scalar.value phase (bitOperand b p u st) = p := by
    simp only [phase, mode, comp, fst, snd, bitOperand, Nat.unpair_pair]
  have selected : B 512 (Scalar.value (selectMode p) (bitOperand b p u st)) :=
    selectMode_value phaseEq hp ▸ out
  exact bitsCore room hp phaseEq (modeAt room rfl hb hp stBound hu selected) out

#print axioms bitStepHit
end Roadmap45.ASTTableCapacity
