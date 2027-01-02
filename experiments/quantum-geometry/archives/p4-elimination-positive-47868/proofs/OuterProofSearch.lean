import VerifiedFixedRequestV2
import D5.S3.Quantum.Algebra.AffineWalsh.BiTagSixStateUniversal
import D5.S3.Quantum.Algebra.AffineWalsh.AxisTapeUniversal

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute
open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open P4PreparedEliminationRoot (Γ A root raw)
open IndexedWindow (positive resultWire witness)
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSKSixStateAcceptance (table)
open BiTagSixStateUniversal (initialConfig readValue word_halt_value)
open AxisTapeUniversal (runLane initialLane Aligned)
open CircuitTick (circuitRun)
open Nat.Partrec (Code)

theorem evaluatesOriginal : resultWire ∈ positive.eval raw :=
  Code.evaln_sound (fixed_positive_at_cap (by
    exact (Classical.choose_spec (Classical.choose_spec CheckerContinuation.fullCheckerPath)).1)
    (NormalPathWitness.normal_path_of_prefix NormalFullContinuation.actualPrefix103488))

theorem original_search_halts :
    ∃ ticks out,
      run table ticks (initialConfig positive raw) = some (.inr (true,out)) ∧
      circuitRun ticks (initialConfig positive raw) = some (.inr (true,out)) ∧
      runLane ticks (initialLane positive raw) = some (.inr (true,out)) ∧
      readValue out = some resultWire ∧
      TypedSKProofWire.decode Γ A resultWire = some (root,witness) ∧
      TypedSKExecutableAcceptance.accept Γ root A witness = .ok () := by
  have bridge := word_halt_value positive raw
  obtain ⟨steps,out,ticked,read⟩ := (bridge.2.1 resultWire).mp evaluatesOriginal
  have sync : Aligned (initialConfig positive raw) (initialLane positive raw) := ⟨0,rfl,rfl⟩
  have lawful : (initialConfig positive raw).Valid 6 := encode_config_valid _ _ _
  exact ⟨steps,out,ticked,(bridge.2.2.2.1 steps).trans ticked,
    (AxisTapeUniversal.run_lane_eq_run steps _ _ lawful sync).trans ticked,read,
    actual_positive_request.2.1,actual_positive_request.2.2⟩

#print axioms evaluatesOriginal
#print axioms original_search_halts
end Roadmap45.ReportRoute
