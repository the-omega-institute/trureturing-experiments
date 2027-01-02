import ContextWidthCapacity

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.PositiveFrontCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting
open D5.S0.Rewriting.P4Radix
open P4Radix.LoadCheck
open P4PreparedEliminationRoot (raw)
open P4Radix.ImportWord (word bit limit)
open P4Radix.Checker.Wide (evaln_comp_frame)
local notation "ceiling" => Roadmap45.GuardBounds.cap
open Roadmap45.IndexedWindow.Bounded (big)
open private Scalar Scalar.code Scalar.value fst snd arg lit comp pair inc add add_value
  from D5.S0.Rewriting.TypedSKRunCode
open private visit scan finish action numeralBit phase length buffer
  env state visit_inside numeral_bit accepts_next from WideElimFrame
open private delimiter needsPayload payload from WideElimFrame
open private D5.S0.Rewriting.P4WideElimFrame.closed from WideElimFrame
open private branch from AtomSingleTest
open private lessFlag lessFlag_value equalFlag equalFlag_value from PairBoundaryCode
open private enoughCap compareAdmissible from PositiveFrontCapacity
open private goalBits originalLen originalData original_scan_input
  routeActual from ContextWidthCapacity
open P4WideDigits (readAt read_at)
open Lax51Proofs.RamToTM (bitsValue)

private theorem projectionHit {k x : Nat} (fit : x < k) (d i : Nat) :
    Hit k (readAt d i) x := by
  induction d generalizing x i with
  | zero => exact idHit fit
  | succ d ih =>
    rw [readAt]
    split
    · exact chain (f fit) (ih (subL fit) i)
    · exact chain (s fit) (ih (subR fit) (i-2^d))

private theorem flagGate {x b : Nat} {p z u : Scalar} (hx : B 768 x) (hb : b ≤ 1)
    (check : Hit ceiling p x) (val : Scalar.value p x = b)
    (chosen : Hit ceiling (if b = 0 then z else u) x) :
    Hit ceiling (branch p z u) x := by
  have route := routeActual (z:=z) (u:=u) hx hb check val
  by_cases zero : b = 0
  · simp only [zero, ite_true] at route chosen
    exact route.trans (chosen.trans (congrArg some (by simp only [branch, val, zero, ite_true])))
  · simp only [ite_eq_right zero] at route chosen
    exact route.trans (chosen.trans (congrArg some (by simp only [branch, val, zero, ite_false])))

/-- At an in-range position, the original visit feeds the actual decoded
cell and actual scanner state into the action. -/
private theorem visitGate {x i : Nat} (hx : B 768 x) (room : i < 128)
    (width : x.unpair.1.unpair.1 < 128) (inside : i < x.unpair.1.unpair.1)
    (acts : Hit ceiling action (Nat.pair (Scalar.value (numeralBit i) x) x.unpair.2)) :
    Hit ceiling (visit i) x := by
  let insideTest := comp lessFlag (pair (lit i) (comp fst fst))
  let padding := branch (numeralBit i) snd (lit 0)
  let body := comp action (pair (numeralBit i) snd)
  have full := big enoughCap (grow hx (by decide))
  have declared := left (f full) (subL full)
  have test : Hit ceiling insideTest x := by
    apply chain (both (constHit full (room.trans (by decide +kernel))) declared)
    simp only [pair, comp, lit, fst]
    exact compareAdmissible enoughCap (room.trans (by decide)) (width.trans (by decide))
  have entered : Scalar.value insideTest x = 1 := by
    simp only [insideTest, comp, pair, lit, fst, lessFlag_value, inside, ite_true]
  have digits : Hit ceiling (numeralBit i) x := by
    rw [numeralBit, ite_eq_left room]
    have block := right (f full) (subL full)
    exact chain block (projectionHit (subR (subL full)) 7 i)
  have hitBody : Hit ceiling body x := chain (both digits (s full)) acts
  have take : Hit ceiling (branch insideTest padding body) x :=
    flagGate hx le_rfl test entered (by simpa only [one_ne_zero, ite_false] using hitBody)
  exact both (f full) take

private theorem firstShell {x : Nat} (fit : x < ceiling) (h : Scalar.value phase x = 1) :
    Hit ceiling (comp equalFlag (pair phase (lit 1))) x := by
  have p := left (s fit) (subR fit)
  have pairTest := both p (constHit fit (n:=1) (by decide +kernel))
  have proc : Hit ceiling equalFlag (Nat.pair 1 1) := by
    have smallInput : B 1024 (Nat.pair 1 1) := by unfold B; decide +kernel
    exact Roadmap45.IndexedWindow.Bounded.tinyChoice enoughCap smallInput
      (chain (i (by decide +kernel)) (f (by decide +kernel)))
      (by unfold B; decide +kernel) 1 0 le_rfl (by decide)
  exact chain pairTest (by simp only [pair, lit, h]; exact proc)

private theorem nextDelimiter (stack : Nat) (prior : D5.S0.Rewriting.TypedSKCodec.Bits)
    (room : B 768 (Nat.pair 1 (state 1 prior stack))) :
    Hit ceiling action (Nat.pair 1 (state 1 prior stack)) := by
  let x := Nat.pair 1 (state 1 prior stack)
  have full := big enoughCap (grow room (by decide))
  have phasePath : Hit ceiling phase x := left (s full) (subR full)
  have mode : Scalar.value phase x = 1 := by
    simp only [x, phase, comp, fst, snd, state, Nat.unpair_pair]
  have delim : Scalar.value fst x = 1 := by simp only [x, fst, Nat.unpair_pair]
  have yes : Hit ceiling needsPayload x := both (constHit full (by decide +kernel)) (right (s full) (subR full))
  have delimHit : Hit ceiling delimiter x :=
    flagGate room le_rfl (f full) delim (by simpa only [one_ne_zero, ite_false] using yes)
  have gate : Scalar.value (comp equalFlag (pair phase (lit 1))) x = 1 := by
    simp only [comp, pair, lit, mode, equalFlag_value, ite_true]
  have second := flagGate room le_rfl (firstShell full mode) gate
    (by simpa only [one_ne_zero, ite_false] using delimHit :
      Hit ceiling (if 1 = 0 then payload else delimiter) x)
  change Hit ceiling (branch phase (lit 0) (branch (comp equalFlag (pair phase (lit 1))) payload delimiter)) x
  exact flagGate room le_rfl phasePath mode (by simpa only [one_ne_zero, ite_false] using second)

def firstScanFrame : Nat := Nat.pair (env goalBits) (state 2 [] 0)

theorem firstVisit :
    (Scalar.code (visit 0)).evaln ceiling scanInput = some firstScanFrame := by
  have fit : bitsValue goalBits < limit 7 := by rw [originalData]; decide +kernel
  have oneBit : (goalBits.getD 0 false).toNat = 1 := by
    have eq := numeral_bit goalBits 0 (state 1 [] 0) fit
    rw [← original_scan_input] at eq
    have fromRaw : Scalar.value (numeralBit 0) scanInput = 1 := by decide +kernel
    exact eq.symm.trans fromRaw
  have letter : Scalar.value (numeralBit 0) scanInput = 1 := by decide +kernel
  have right : scanInput.unpair.2 = state 1 [] 0 := by simp only [scanInput, Nat.unpair_pair, state]; rfl
  have caseHit : Hit ceiling action (Nat.pair (Scalar.value (numeralBit 0) scanInput) scanInput.unpair.2) := by
    rw [letter, right]
    exact nextDelimiter 0 [] (by unfold B; decide +kernel)
  have run := visitGate (x:=scanInput) (i:=0) (by unfold B; decide +kernel)
    (by decide) (by decide +kernel) (by decide +kernel) caseHit
  have value : Scalar.value (visit 0) scanInput = firstScanFrame := by
    rw [original_scan_input, visit_inside _ _ _ (by rw [originalLen]; decide) fit, oneBit, accepts_next]
    rfl
  exact run.trans (congrArg some value)

theorem readerAfterFirstVisit :
    P4BoundedOrderedFields.reader.evaln ceiling raw =
      ((Scalar.code (scan 1 79)).evaln ceiling firstScanFrame).bind ((Scalar.code finish).evaln ceiling) := by
  rw [readerAfterBoot]
  change ((Code.comp (Scalar.code (scan 1 79)) (Scalar.code (visit 0))).evaln ceiling scanInput).bind _ = _
  rw [evaln_comp_frame, firstVisit, Option.bind_some]

#print axioms firstVisit
#print axioms readerAfterFirstVisit

end Roadmap45.PositiveFrontCapacity
