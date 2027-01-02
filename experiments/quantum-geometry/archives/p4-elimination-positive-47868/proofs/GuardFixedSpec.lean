import GuardOuterConnect
import GuardChecker
import GuardTail
import BoundedTrajectoryWire

set_option autoImplicit false
set_option exponentiation.threshold 4096
namespace Roadmap45.FixedGuardCapacity

open D5.S0.Rewriting.P4PreparedEliminationRoot (raw)
open GuardBounds (cap physical subject)

theorem guard_at_cap
    (claim : ClaimRepair.claimFrame.evaln cap raw = some 966)
    (strip : (BinaryStrip.run 6).evaln cap (Nat.pair 38 subject) = some 444155640) :
    (GuardedWire.run 6).evaln cap physical = some IndexedWindow.resultWire :=
  (run_to_afterCheck (checker_of_claim claim)).trans (afterCheck_at_cap strip)

#print axioms guard_at_cap
end Roadmap45.FixedGuardCapacity
