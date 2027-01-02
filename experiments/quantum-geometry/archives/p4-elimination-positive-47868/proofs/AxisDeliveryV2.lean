import P4BoundedDelivery
import D5.S3.Quantum.Algebra.AffineWalsh.AxisTapeUniversal
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open P4PreparedEliminationRoot (Γ A root raw)
open IndexedWindow (resultWire positive witness)
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSKSixStateAcceptance (initial table observation)
open TypedSKSixStateEquivalence (firstBudget first_budget_spec)
open TypedSKProofWireBounds (request wireBounds MachinePeak)
open CircuitTick (circuitRun)
open private fixedProgram from D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance

def firstLane := AxisTapeFeedback.initialLane 0 (initial preparedClaim).tape

theorem axis_agreement (fuel : Nat) :
    AxisTapeUniversal.runLane fuel firstLane = run table fuel (initial preparedClaim) := by
  have valid : (initial preparedClaim).Valid 6 := by
    unfold TypedSKSixStateAcceptance.initial BiTagSixStateUniversal.initialConfig
    exact encode_config_valid _ _ _
  have aligned : AxisTapeUniversal.Aligned (initial preparedClaim) firstLane := ⟨0,rfl,rfl⟩
  exact AxisTapeUniversal.run_lane_eq_run fuel _ _ valid aligned

theorem axis_delivery (checker : CheckerInterior) (normal : NormalInterior) :
    ∃ wire out, positive.evaln GuardBounds.cap raw = some wire ∧
      TypedSKProofWire.decode Γ A wire = some (root,witness) ∧
      Nonempty (MachinePeak table (initial preparedClaim)
        (firstBudget preparedClaim) outerCaps.1 outerCaps.2 out) ∧
      circuitRun outerCaps.1 (initial preparedClaim) = some (.inr (true,out)) ∧
      AxisTapeUniversal.runLane outerCaps.1 firstLane = some (.inr (true,out)) ∧
      (∀ k < firstBudget preparedClaim, AxisTapeUniversal.runLane k firstLane = none) ∧
      observation out = some (.ok ()) := by
  obtain ⟨wire,out,result,decode,peak,circuit,obs⟩ := delivery checker normal
  obtain ⟨physical⟩ := peak
  exact ⟨wire,out,result,decode,⟨physical⟩,circuit,
    (axis_agreement _).trans physical.bounded_run,
    fun k hk => (axis_agreement k).trans ((first_budget_spec preparedClaim).1 k hk),obs⟩

#print axioms axis_agreement
#print axioms axis_delivery
end Roadmap45.ReportRoute
