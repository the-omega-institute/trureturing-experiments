import AxisDeliveryV2
import CheckerContinuationComplete
import ContinuationTo103488
import BoundaryControlsV3

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute
open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open P4PreparedEliminationRoot (Γ A root raw)
open IndexedWindow (positive resultWire witness)
open TypedSKExecutableAcceptance (checkingTarget normalizingTarget)
open TypedSKProofAcceptance (readRun)
open TypedSKCodec (encodeInput encodeResult)
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSKSixStateAcceptance (initial table observation)
open TypedSKSixStateEquivalence (firstBudget)
open TypedSKProofWireBounds (MachinePeak)
open CircuitTick (circuitRun)

theorem actual_positive_request :
    positive.evaln (2^4096) 247804206491168184547999538510119737929423836 =
      some 101784873768827724566103926846891649754533044220884407358046577943169829336193873259426761569792830256902444464919827513782485987914384828075109844474534768259876477 ∧
    TypedSKProofWire.decode Γ A resultWire = some (root, witness) ∧
    TypedSKExecutableAcceptance.accept Γ root A witness = .ok () :=
  positive_receipt CheckerContinuation.continuation NormalFullContinuation.full_continuation

theorem controls :
    TypedSKExecutableAcceptance.accept Γ root A ⟨133424,103493,root⟩ = .error (.checkRun .fuel) ∧
    TypedSKExecutableAcceptance.accept Γ root A ⟨133425,103492,root⟩ = .error (.evaluationRun .fuel) ∧
    TypedSKExecutableAcceptance.accept Γ root (.atom 1) witness = .error .typeResultMismatch ∧
    TypedSKExecutableAcceptance.accept Γ root A ⟨133425,103493,.var 0⟩ = .error .normalFormMismatch :=
  original_rejections CheckerContinuation.continuation NormalFullContinuation.full_continuation

theorem bounded_delivery :
    ∃ wire out, positive.evaln GuardBounds.cap raw = some wire ∧
      TypedSKProofWire.decode Γ A wire = some (root,witness) ∧
      Nonempty (MachinePeak table (initial preparedClaim)
        (firstBudget preparedClaim) outerCaps.1 outerCaps.2 out) ∧
      circuitRun outerCaps.1 (initial preparedClaim) = some (.inr (true,out)) ∧
      AxisTapeUniversal.runLane outerCaps.1 firstLane = some (.inr (true,out)) ∧
      (∀ k < firstBudget preparedClaim, AxisTapeUniversal.runLane k firstLane = none) ∧
      observation out = some (.ok ()) :=
  axis_delivery CheckerContinuation.continuation NormalFullContinuation.full_continuation

#print axioms actual_positive_request
#print axioms controls
#print axioms bounded_delivery
end Roadmap45.ReportRoute
