import GuardCore

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
set_option maxHeartbeats 300000
namespace Roadmap45.FixedGuardCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting.P4Radix.LoadCheck (f s)
open GuardBounds (cap physical)
open private Scalar Scalar.code Scalar.value fst snd comp guarded
  from D5.S0.Rewriting.TypedSKRunCode
open private afterCheck prepared inflate from GuardedWire
open private testNormal from Wire
open private testClaimFast from ClaimRepair
open private emitFast from FastWireStrip

attribute [local irreducible] testClaimFast testNormal emitFast physical prepared

theorem afterCheck_to_emit
    (normal : (Scalar.code testNormal).evaln cap physical = some 1) :
    (Scalar.code (afterCheck 6)).evaln cap resident = (Scalar.code (emitFast 6)).evaln cap physical := by
  let flag := comp testNormal inflate
  let body := comp (emitFast 6) inflate
  have checkNorm : (Scalar.code flag).evaln cap resident = some 1 :=
    (compose_at (a:=testNormal) inflate_hit).trans normal
  have resume : (Code.prec .zero (.comp (Scalar.code body) .left)).evaln cap
      (Nat.pair resident 1) = (Scalar.code body).evaln cap resident :=
    (GuardBounds.fixed_guard_resumes Code.zero (Scalar.code body)).2
  unfold afterCheck
  calc
    (Scalar.code (guarded flag body)).evaln cap resident = (Scalar.code body).evaln cap resident :=
      guarded_at (flag:=flag) checkNorm resume
    _ = (Scalar.code (emitFast 6)).evaln cap physical := compose_at (a:=emitFast 6) inflate_hit

#print axioms afterCheck_to_emit
end Roadmap45.FixedGuardCapacity
