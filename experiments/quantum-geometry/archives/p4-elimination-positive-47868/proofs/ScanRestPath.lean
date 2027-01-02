import ScanRestLocal

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.PositiveFrontCapacity

open D5.S0.Rewriting D5.S0.Rewriting.P4Radix P4Radix.LoadCheck
open TypedSKCodec (Bits)
open Nat.Partrec (Code)
open P4Radix.Checker.Wide (evaln_comp_frame)
local notation "ceiling" => Roadmap45.GuardBounds.cap
open private Scalar Scalar.code Scalar.value fst snd lit pair comp from D5.S0.Rewriting.TypedSKRunCode
open private scan visit state action numeralBit accepts_stop accepts_digit accepts_next branch_value
  from WideElimFrame
open private push from GoalFrameSequenceFast
open private lessFlag_value from PairBoundaryCode
open private closeHit rawEnvBound from ScanRestLocal
open private visitGate nextDelimiter from ScanIngressCapacity
open private goalBits from ContextWidthCapacity

/-- A proof-side view of the two live modes of the original field scanner. -/
inductive LiveField where
  | delimiter (prior : Bits) (stack : Nat)
  | payload (prior : Bits) (stack : Nat)

def LiveField.number : LiveField → Nat
  | .delimiter prior stack => state 1 prior stack
  | .payload prior stack => state 2 prior stack

def LiveField.step : LiveField → Bool → LiveField
  | .delimiter prior stack, false => .delimiter [] (push stack prior)
  | .delimiter prior stack, true => .payload prior stack
  | .payload prior stack, b => .delimiter (prior ++ [b]) stack

def LiveField.valid : LiveField → Bool
  | .delimiter prior stack => decide (state 1 prior stack < 2^384)
  | .payload prior stack => decide (state 2 prior stack < 2^384 ∧ prior.length < 20)

private theorem LiveField.capacity (slot : LiveField) (h : slot.valid = true) :
    B 384 slot.number := by
  cases slot with
  | delimiter prior stack => exact (of_decide_eq_true h : state 1 prior stack < 2^384)
  | payload prior stack =>
    exact (of_decide_eq_true h : state 2 prior stack < 2^384 ∧ prior.length < 20).1

private theorem scalarAction {slot : LiveField} (h : slot.valid = true) (b : Bool) :
    Scalar.value action (Nat.pair b.toNat slot.number) = (slot.step b).number := by
  cases slot with
  | delimiter prior stack =>
    cases b
    · exact accepts_stop prior stack
    · exact accepts_next prior stack
  | payload prior stack =>
    exact accepts_digit prior stack b
      (of_decide_eq_true h : state 2 prior stack < 2^384 ∧ prior.length < 20).2

private theorem actionHit {slot : LiveField} (h : slot.valid = true) (b : Bool) :
    Hit ceiling action (Nat.pair b.toNat slot.number) := by
  have bitFits : b.toNat ≤ 1 := by cases b <;> decide
  have capacity : B 768 (Nat.pair b.toNat slot.number) :=
    bound (small (p:=384) (by decide) bitFits) (slot.capacity h)
  cases slot with
  | delimiter prior stack =>
    cases b
    · exact closeHit prior stack capacity
    · exact nextDelimiter stack prior capacity
  | payload prior stack =>
    exact readPayload prior stack
      (of_decide_eq_true h : state 2 prior stack < 2^384 ∧ prior.length < 20).2 capacity

private theorem sourceVisit {i : Nat} {slot : LiveField} (h : slot.valid = true) (inside : i < 75) :
    (Scalar.code (visit i)).evaln ceiling (Nat.pair rawEnv slot.number) =
      some (Nat.pair rawEnv (slot.step (rawBit i)).number) := by
  have hi : i < 128 := by omega
  let x := Nat.pair rawEnv slot.number
  have room : B 768 x := bound rawEnvBound (slot.capacity h)
  have width : x.unpair.1.unpair.1 = 75 := by
    simp only [x, rawEnv, Nat.unpair_pair]
  have pick : Scalar.value (numeralBit i) x = (rawBit i).toNat := numeralValue i _ hi
  have resident : x.unpair.2 = slot.number := by simp only [x, Nat.unpair_pair]
  have child : Hit ceiling action (Nat.pair (Scalar.value (numeralBit i) x) x.unpair.2) := by
    rw [pick, resident]
    exact actionHit h (rawBit i)
  have run := visitGate (x:=x) (i:=i) room hi (width.symm ▸ (by decide : 75 < 128))
    (width.symm ▸ inside) child
  have result : Scalar.value (visit i) x = Nat.pair rawEnv (slot.step (rawBit i)).number := by
    unfold visit
    simp only [comp, pair, fst, lit, width, lessFlag_value, inside, ite_true, branch_value,
      one_ne_zero, ite_false, pick, snd, resident, scalarAction h]
    simp only [x, Nat.unpair_pair]
  exact run.trans (congrArg some result)

/-- Offset j counts visits after offset 1. Every source bit is obtained
from the original raw value and the runtime object still runs its own AST. -/
def slotAt : Nat → LiveField
  | 0 => .delimiter [true] 0
  | j+1 => if j+2 < 75 then (slotAt j).step (rawBit (j+2)) else slotAt j

def scanFrameAt (j : Nat) : Nat := Nat.pair rawEnv (slotAt j).number

theorem scopeStep {j : Nat} (bounds : j < 78) (valid : (slotAt j).valid = true) :
    (Scalar.code (visit (j+2))).evaln ceiling (scanFrameAt j) =
      some (scanFrameAt (j+1)) := by
  have width : j+2 < 128 := by omega
  by_cases inside : j+2 < 75
  · simpa only [scanFrameAt, slotAt, inside, ite_true] using sourceVisit valid inside
  · have padded := paddingExact (Nat.le_of_not_gt inside) width
      (bound rawEnvBound ((slotAt j).capacity valid))
    simpa only [scanFrameAt, slotAt, inside, ite_false] using padded

theorem initialFrameEq : scanFrameAt 0 = secondScanFrame := by
  rw [scanFrameAt, rawEnvExact, secondScanFrame]
  rfl

/-- Composition follows the actual Scan AST in increasing offset order. -/
theorem scanChunk (start len : Nat) (within : start+len ≤ 78)
    (valid : ∀ j, start ≤ j → j < start+len+1 → (slotAt j).valid = true) :
    (Scalar.code (scan (start+2) len)).evaln ceiling (scanFrameAt start) =
      some (scanFrameAt (start+len)) := by
  induction len generalizing start with
  | zero =>
    have bound := bound rawEnvBound ((slotAt start).capacity (valid start le_rfl (by omega)))
    have le : scanFrameAt start < ceiling := grow bound (by decide : 768 ≤ 4096)
    change (Scalar.code (scan (start+2) 0)).evaln ceiling (scanFrameAt start) = some (scanFrameAt start)
    exact idHit le
  | succ len ih =>
    have here := valid start le_rfl (by omega)
    have step := scopeStep (j:=start) (by omega) here
    have rest := ih (start+1) (by omega) (fun j lo hi => valid j (by omega) (by omega))
    change (Code.comp (Scalar.code (scan (start+2+1) len)) (Scalar.code (visit (start+2)))).evaln
      ceiling (scanFrameAt start) = _
    rw [evaln_comp_frame, step, Option.bind_some]
    simpa only [show start+2+1 = start+1+2 by omega, show start+(len+1) = start+1+len by omega] using rest

#print axioms scopeStep
#print axioms scanChunk

end Roadmap45.PositiveFrontCapacity
