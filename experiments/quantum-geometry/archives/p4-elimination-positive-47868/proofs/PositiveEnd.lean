import FixedRequest

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.P4PreparedEliminationRoot (raw)
open RandomAccessTape (Window)
open IndexedWindow (positive resultWire CheckerPath NormalPath)

theorem fixed_request_identity :
    raw = 247804206491168184547999538510119737929423836 ∧
    raw.size = 148 ∧ GuardBounds.subject = 524590384588086760116186038331 ∧
    GuardBounds.subject.size = 99 ∧ resultWire.size = 545 := by decide +kernel

/-- The original fixed request is the only argument to the composite Code.
The two paths occur exclusively in the proof of its bounded evaluation. -/
theorem answer_at_cap {q : Nat → Word} {w : Nat → Window} {last : Word} {final : Window}
    (checker : CheckerPath q w) (normal : NormalPath last final) :
    positive.evaln (2^4096) 247804206491168184547999538510119737929423836 =
      some 101784873768827724566103926846891649754533044220884407358046577943169829336193873259426761569792830256902444464919827513782485987914384828075109844474534768259876477 := by
  rw [← fixed_request_identity.1, ← IndexedWindow.wire_number]
  exact fixed_positive_at_cap checker normal

#print axioms fixed_request_identity
#print axioms answer_at_cap
end Roadmap45.ReportRoute
