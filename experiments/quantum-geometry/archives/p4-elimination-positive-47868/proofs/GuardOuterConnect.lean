import GuardOuterPair

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxHeartbeats 120000
set_option maxRecDepth 8192
namespace Roadmap45.FixedGuardCapacity

open GuardBounds (cap physical)
open private Scalar Scalar.code fst snd comp guarded from D5.S0.Rewriting.TypedSKRunCode
open private afterCheck prepared from GuardedWire
open private testClaimFast from ClaimRepair

theorem originalScalar : GuardedWire.scalar 6 = comp (guarded fst (comp (afterCheck 6) snd)) prepared := rfl

attribute [local irreducible] checkerCarry resident physical afterCheck prepared testClaimFast

theorem run_to_afterCheck
    (claim : (Scalar.code testClaimFast).evaln cap physical = some 1) :
    (GuardedWire.run 6).evaln cap physical = (Scalar.code (afterCheck 6)).evaln cap resident := by
  unfold GuardedWire.run
  rw [originalScalar]
  exact outer_pair prepared (afterCheck 6) physical checkerCarry resident
    (prepared_hit claim) prepared_shape checker_carry_fits carry_wrap_guards.1 carry_wrap_guards.2

#print axioms run_to_afterCheck
end Roadmap45.FixedGuardCapacity
