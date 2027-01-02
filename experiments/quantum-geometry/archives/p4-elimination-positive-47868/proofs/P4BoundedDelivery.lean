import EndpointJoin
import D5.S3.Quantum.Algebra.AffineWalsh.TypedSKProofWireBounds

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open P4PreparedEliminationRoot (Γ A root raw)
open IndexedWindow (resultWire positive witness)
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSKSixStateAcceptance (initial table observation)
open TypedSKSixStateEquivalence (firstBudget)
open TypedSKProofWireBounds (request wireBounds MachinePeak)
open CircuitTick (circuitRun)

def preparedClaim := request Γ A (root,witness)
def outerCaps := wireBounds Γ A 545

theorem exact_frame_bound : resultWire < 2^545 ∧ 2^544 ≤ resultWire := by
  rw [IndexedWindow.wire_number]
  decide +kernel

/-- The exact same wire can be consumed by the landed width theorem.
The two source paths occur only in the proof, and the outer bound is
an expression in the earlier definition, not a measured step count. -/
theorem delivery (checker : CheckerInterior) (normal : NormalInterior) :
    ∃ wire out, positive.evaln GuardBounds.cap raw = some wire ∧
      TypedSKProofWire.decode Γ A wire = some (root,witness) ∧
      Nonempty (MachinePeak table (initial preparedClaim)
        (firstBudget preparedClaim) outerCaps.1 outerCaps.2 out) ∧
      circuitRun outerCaps.1 (initial preparedClaim) = some (.inr (true,out)) ∧
      observation out = some (.ok ()) := by
  have result := positive_receipt checker normal
  have proof := TypedSKProofWireBounds.decoded_terminal Γ A 545 resultWire root witness
    exact_frame_bound.1 result.2.1
  obtain ⟨out,peak,circuit,obs⟩ := proof
  rw [result.2.2] at obs
  refine ⟨resultWire,out,?_,result.2.1,peak,circuit,obs⟩
  exact (accepted_from_traces (CheckerPrefix.fixed_trace_of_middle checker)
    (NormalPathWitness.live_append NormalPrefixFirstBlock.first256 normal)).1

#print axioms exact_frame_bound
#print axioms delivery
end Roadmap45.ReportRoute
