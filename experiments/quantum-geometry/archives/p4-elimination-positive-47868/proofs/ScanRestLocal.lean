import ScanActionCapacity

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.PositiveFrontCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting D5.S0.Rewriting.P4Radix P4Radix.LoadCheck
open P4PreparedEliminationRoot (raw)
open TypedSKCodec (Bits)
open TypedSKValueCodec (bitCode)
open P4Radix.ImportWord (word bit)
open P4Radix.Checker.Wide (evaln_comp_frame)
open Roadmap45.IndexedWindow.Bounded (big)
local notation "ceiling" => Roadmap45.GuardBounds.cap
open private Scalar Scalar.code Scalar.value fst snd arg lit comp pair inc
  from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value equalFlag equalFlag_value from PairBoundaryCode
open private action phase length buffer visit scan closedNext close payload delimiter
  needsPayload state accepts_digit accepts_stop accepts_next numeralBit env visit_inside visit_outside
  branch_value from WideElimFrame
open private D5.S0.Rewriting.P4WideElimFrame.closed from WideElimFrame
open private branch from AtomSingleTest
open private goalBits originalLen originalData from ContextWidthCapacity
open private flagGate firstShell visitGate nextDelimiter projectionHit from ScanIngressCapacity
open private compareAdmissible enoughCap from PositiveFrontCapacity
open private push from GoalFrameSequenceFast
open private bit_eq from WideDigits

private theorem closeHit (prior : Bits) (stack : Nat)
    (room : B 768 (Nat.pair 0 (state 1 prior stack))) :
    Hit ceiling action (Nat.pair 0 (state 1 prior stack)) := by
  let x := Nat.pair 0 (state 1 prior stack)
  have full := big enoughCap (grow room (by decide))
  have phasePath : Hit ceiling phase x := left (s full) (subR full)
  have mode : Scalar.value phase x = 1 := by
    simp only [x, phase, comp, fst, snd, state, Nat.unpair_pair]
  have data : Hit ceiling buffer x := left (right (s full) (subR full)) (subR (subR full))
  have stk : Hit ceiling D5.S0.Rewriting.P4WideElimFrame.closed x :=
    right (right (s full) (subR full)) (subR (subR full))
  have assembled : Hit ceiling (pair buffer D5.S0.Rewriting.P4WideElimFrame.closed) x := both data stk
  have packed : Scalar.value (pair buffer D5.S0.Rewriting.P4WideElimFrame.closed) x < ceiling := by
    simp only [x, pair, buffer, D5.S0.Rewriting.P4WideElimFrame.closed, comp, fst, snd,
      state, Nat.unpair_pair]
    simpa only [state, Nat.unpair_pair] using (subR (subR full))
  have next : Hit ceiling closedNext x := chain assembled (i packed)
  have closeArm : Hit ceiling close x :=
    both (constHit full (n:=1) (by decide +kernel))
      (both (constHit full (n:=0) (by decide +kernel)) next)
  have delim : Scalar.value fst x = 0 := by simp only [x, fst, Nat.unpair_pair]
  have delimHit : Hit ceiling delimiter x :=
    flagGate room (by decide) (f full) delim (by simpa only [ite_true] using closeArm)
  have gate : Scalar.value (comp equalFlag (pair phase (lit 1))) x = 1 := by
    simp only [comp, pair, lit, mode, equalFlag_value, ite_true]
  have second := flagGate room le_rfl (firstShell full mode) gate
    (by simpa only [one_ne_zero, ite_false] using delimHit :
      Hit ceiling (if 1 = 0 then payload else delimiter) x)
  change Hit ceiling (branch phase (lit 0) (branch (comp equalFlag (pair phase (lit 1))) payload delimiter)) x
  exact flagGate room le_rfl phasePath mode (by simpa only [one_ne_zero, ite_false] using second)

/-- The original declared width paired with the original numeral's balanced
128-cell digit block. The width guard still admits 75 source cells. -/
def rawEnv : Nat := Nat.pair 75 (word 7 raw.unpair.2)

theorem rawEnvExact : rawEnv = env goalBits := by
  simp only [rawEnv, env, originalLen, originalData]

private theorem rawEnvBound : B 384 rawEnv := by unfold B; decide +kernel

/-- Only the proof reads this coordinate with testBit. Code uses numeralBit. -/
def rawBit (i : Nat) : Bool := raw.unpair.2.testBit i

theorem numeralValue (i s : Nat) (hi : i < 128) :
    Scalar.value (numeralBit i) (Nat.pair rawEnv s) = (rawBit i).toNat := by
  have bitRead := P4WideDigits.read_at 7 i (bit raw.unpair.2) hi
  simp only [numeralBit, hi, ite_true, comp, fst, snd, rawEnv, Nat.unpair_pair, word,
    bitRead, bit_eq, rawBit]

private theorem numeralHit {k s i : Nat} (full : Nat.pair rawEnv s < k) (hi : i < 128) :
    Hit k (numeralBit i) (Nat.pair rawEnv s) := by
  rw [numeralBit, ite_eq_left hi]
  exact chain (right (f full) (subL full)) (projectionHit (subR (subL full)) 7 i)

private theorem paddingHit {i s : Nat} (outside : 75 ≤ i) (hi : i < 128)
    (room : B 768 (Nat.pair rawEnv s)) :
    Hit ceiling (visit i) (Nat.pair rawEnv s) := by
  let x := Nat.pair rawEnv s
  let inside := comp lessFlag (pair (lit i) (comp fst fst))
  let pad := branch (numeralBit i) snd (lit 0)
  let body := comp action (pair (numeralBit i) snd)
  have full := big enoughCap (grow room (by decide))
  have checked : Hit ceiling inside x := by
    have n : i < ceiling := hi.trans (by decide +kernel)
    apply chain (both (constHit full n) (left (f full) (subL full)))
    simp only [pair, comp, fst, lit, rawEnv, Nat.unpair_pair]
    exact compareAdmissible enoughCap (hi.trans (by decide)) (by unfold B; decide)
  have testValue : Scalar.value inside x = 0 := by
    simp only [inside, comp, pair, lit, fst, lessFlag_value, x, rawEnv, Nat.unpair_pair,
      Nat.not_lt.mpr outside, ite_false]
  have isZero : rawBit i = false :=
    Nat.testBit_lt_two_pow ((by decide +kernel : raw.unpair.2 < 2^75).trans_le
      (Nat.pow_le_pow_right (by decide) outside))
  have digitValue : Scalar.value (numeralBit i) x = 0 := by
    rw [numeralValue i s hi, isZero]
    rfl
  have padHit : Hit ceiling pad x :=
    flagGate room (by decide) (numeralHit full hi) digitValue (by simpa using (D5.S0.Rewriting.P4Radix.LoadCheck.s full))
  have pass : Hit ceiling (branch inside pad body) x :=
    flagGate room (by decide) checked testValue (by simpa using padHit)
  exact both (f full) pass

theorem paddingExact {i s : Nat} (outside : 75 ≤ i) (hi : i < 128)
    (room : B 768 (Nat.pair rawEnv s)) :
    (Scalar.code (visit i)).evaln ceiling (Nat.pair rawEnv s) = some (Nat.pair rawEnv s) := by
  have h := paddingHit outside hi room
  have fit : Lax51Proofs.RamToTM.bitsValue goalBits < ImportWord.limit 7 := by
    rw [originalData]; decide +kernel
  have declared : goalBits.length ≤ i := by rw [originalLen]; exact outside
  have scalar : Scalar.value (visit i) (Nat.pair rawEnv s) = Nat.pair rawEnv s := by
    simpa only [← rawEnvExact] using visit_outside goalBits i s declared fit
  exact h.trans (congrArg some scalar)

#print axioms closeHit
#print axioms paddingExact

end Roadmap45.PositiveFrontCapacity
