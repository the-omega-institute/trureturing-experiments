import ScanRestPath

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.PositiveFrontCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting D5.S0.Rewriting.P4Radix
open P4PreparedEliminationRoot (A C raw)
open private Scalar Scalar.code from D5.S0.Rewriting.TypedSKRunCode
open private scan visit state finish from WideElimFrame
open private push typePayload from GoalFrameSequenceFast
open private finishClosed from ContextWidthCapacity
local notation "ceiling" => Roadmap45.GuardBounds.cap

/-- Check each proof-side resident, including the final input to Scan's id.
This checks capacity propositions over simple values, without executing Code. -/
private def checked (start : Nat) : Nat → Bool
  | 0 => (slotAt start).valid
  | n+1 => checked start n && (slotAt (start + (n+1))).valid

private theorem checkedAt {start len : Nat} (h : checked start len = true)
    {j : Nat} (lo : start ≤ j) (hi : j ≤ start+len) : (slotAt j).valid = true := by
  induction len with
  | zero => have eq : j = start := by omega
            simpa only [eq, checked] using h
  | succ len ih =>
    have both : checked start len = true ∧ (slotAt (start+(len+1))).valid = true := by
      simpa only [checked, Bool.and_eq_true_iff] using h
    by_cases endPoint : j = start+(len+1)
    · exact endPoint.symm ▸ both.2
    · exact ih both.1 (by omega)

private theorem firstFits : checked 0 9 = true := by decide +kernel
private theorem secondFits : checked 9 25 = true := by decide +kernel
private theorem thirdFits : checked 34 39 = true := by decide +kernel
private theorem paddingFits : checked 73 5 = true := by decide +kernel

theorem firstField :
    (Scalar.code (scan 2 9)).evaln ceiling secondScanFrame = some (scanFrameAt 9) := by
  rw [← initialFrameEq]
  exact scanChunk 0 9 (by decide) (fun _ lo hi => checkedAt firstFits lo (by omega))

theorem secondField :
    (Scalar.code (scan 11 25)).evaln ceiling (scanFrameAt 9) = some (scanFrameAt 34) :=
  scanChunk 9 25 (by decide) (fun _ lo hi => checkedAt secondFits lo (by omega))

theorem thirdField :
    (Scalar.code (scan 36 39)).evaln ceiling (scanFrameAt 34) = some (scanFrameAt 73) :=
  scanChunk 34 39 (by decide) (fun _ lo hi => checkedAt thirdFits lo (by omega))

theorem paddingSegment :
    (Scalar.code (scan 75 5)).evaln ceiling (scanFrameAt 73) = some (scanFrameAt 78) :=
  scanChunk 73 5 (by decide) (fun _ lo hi => checkedAt paddingFits lo (by omega))

theorem stageEndpoints :
    scanFrameAt 9 = Nat.pair rawEnv (state 1 [] (push 0 (typePayload A))) ∧
    scanFrameAt 34 = Nat.pair rawEnv (state 1 []
      (push (push 0 (typePayload A)) (typePayload P4PreparedEliminationRoot.B))) ∧
    scanFrameAt 73 = materialEnd ∧ scanFrameAt 78 = materialEnd := by
  decide +kernel

private theorem validRest (j : Nat) (hi : j ≤ 78) : (slotAt j).valid = true := by
  by_cases a : j ≤ 9
  · exact checkedAt firstFits (Nat.zero_le j) a
  by_cases b : j ≤ 34
  · exact checkedAt secondFits (by omega) b
  by_cases c : j ≤ 73
  · exact checkedAt thirdFits (by omega) c
  exact checkedAt paddingFits (by omega) hi

/-- The complete, original offset-2 remainder, from the already verified
second-visit frame. The 78 calls and their final continuation all fit. -/
theorem scanRest :
    (Scalar.code (scan 2 78)).evaln ceiling secondScanFrame = some materialEnd := by
  have bounded := scanChunk 0 78 (by decide) (fun j _ hi => validRest j (by omega))
  rw [initialFrameEq, stageEndpoints.2.2.2] at bounded
  exact bounded

theorem readerAtCap :
    P4BoundedOrderedFields.reader.evaln ceiling raw = some orderedStack := by
  rw [readerAfterTwoVisits, scanRest, Option.bind_some]
  exact finishClosed (by unfold P4Radix.LoadCheck.B; decide +kernel)

#print axioms firstField
#print axioms secondField
#print axioms thirdField
#print axioms paddingSegment
#print axioms stageEndpoints
#print axioms scanRest
#print axioms readerAtCap

end Roadmap45.PositiveFrontCapacity
