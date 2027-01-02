import OuterProofSearch
import D5.S0.Computability.WordNetwork.ResourceBounds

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

theorem fixed_claim : TypedSKGoalCodec.decode raw = some (Γ,A) :=
  (TypedSKGoalCodec.decode_exact _ _ _).mpr (by decide +kernel)

theorem all_budget_search :
    ∃ writes last out,
      Advances table writes (initialConfig positive raw) last ∧
      tick table last = .halt true out ∧ last.tape = out ∧
      readValue out = some resultWire ∧
      TypedSKProofWire.decode Γ A resultWire = some (root,witness) ∧
      TypedSKExecutableAcceptance.accept Γ root A witness = .ok () ∧
      (∀ k, let outcome := if writes < k then some (.inr (true,out)) else none
            run table k (initialConfig positive raw) = outcome ∧
            circuitRun k (initialConfig positive raw) = outcome ∧
            runLane k (initialLane positive raw) = outcome) ∧
      (∀ k mid, Advances table k (initialConfig positive raw) mid →
        k ≤ writes ∧ mid.tape.size ≤ out.size) := by
  obtain ⟨steps, out, ticked, _, _, read, decode, accepted⟩ := original_search_halts
  have sync : Aligned (initialConfig positive raw) (initialLane positive raw) := ⟨0,rfl,rfl⟩
  have lawful : (initialConfig positive raw).Valid 6 := encode_config_valid _ _ _
  obtain ⟨writes,last,trace,ended,profile,_,peak⟩ :=
    ResourceBounds.halt_cost table steps _ lawful true out ticked
  have same := tick_valid table last (advances_valid trace lawful).1
  rw [ended] at same
  refine ⟨writes,last,out,trace,ended,same.symm,read,decode,accepted,fun k => ?_,peak⟩
  exact ⟨profile k, ((word_halt_value positive raw).2.2.2.1 k).trans (profile k),
    (AxisTapeUniversal.run_lane_eq_run k _ _ lawful sync).trans (profile k)⟩

#print axioms fixed_claim
#print axioms all_budget_search
end Roadmap45.ReportRoute
