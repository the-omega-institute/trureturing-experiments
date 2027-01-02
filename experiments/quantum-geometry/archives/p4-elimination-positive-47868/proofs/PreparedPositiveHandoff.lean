import FastFromReport
import D5.S0.Computability.WordNetwork.ResourceBounds
import D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateEquivalence

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.PreparedPositiveHandoff

open Nat.Partrec (Code)
open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSKProofAcceptance (Evidence)
open TypedSKProofEvidence (extract)
open P4PreparedEliminationRoot hiding fromReport
open BiTagSixStateUniversal (initialConfig word_halt_value readValue)
open TypedSKSixStateAcceptance (Request initial table observation)
open TypedSKSixStateEquivalence (firstBudget first_budget_spec)
open P4PositiveEndpoint (upgraded upgraded_exact)
open private comp_eval pair_eval left_eval from D5.S0.Rewriting.TypedSKRunCode

def packet : Nat := reportInput raw rows Γ (Nat.pair (Nat.pair 2 marks) 4)

def wire : Code :=
  .comp upgraded (.pair .left Roadmap45.FastFromReport.fromReport)

def start : Config := initialConfig wire packet

def verify (e : Evidence) : Request := ⟨Γ, root, A, e⟩

theorem exact_producer (e : Evidence) (found : extract Γ A = some (root,e)) :
    wire.eval packet = Part.some (TypedSKProofWire.encode Γ A root e) := by
  have left : Code.left.eval packet = Part.some raw := by
    simp only [packet, reportInput, left_eval, Nat.unpair_pair]
  have frame : Roadmap45.FastFromReport.fromReport.eval packet =
      Part.some (TypedSKValueCodec.bitCode (TypedSKCodec.encodeInput Γ root)) :=
    Roadmap45.FastFromReport.fixed
  simp only [wire, comp_eval, pair_eval, left, frame, Part.bind_some, Part.map_some]
  rw [← raw_request]
  exact upgraded_exact Γ A root e found

/-- Read the same original proof wire from the prepared-report machine's
complete terminal tape. The receiver uses that request at its first budget. -/
theorem handoff :
    ∃ (e : Evidence) (writes : Nat) (searchTape verifyTape : Tape),
      (readValue searchTape).bind (TypedSKProofWire.decode Γ A) = some (root,e) ∧
      (∀ budget,
        let result := if writes < budget then some (.inr (true,searchTape)) else none
        run table budget start = result ∧ CircuitTick.circuitRun budget start = result) ∧
      (∀ fuel < firstBudget (verify e), run table fuel (initial (verify e)) = none) ∧
      run table (firstBudget (verify e)) (initial (verify e)) = some (.inr (true,verifyTape)) ∧
      observation verifyTape = some (.ok ()) := by
  obtain ⟨e,found,_,accepted⟩ := positive_acceptance
  let w := TypedSKProofWire.encode Γ A root e
  have emits : w ∈ wire.eval packet := by
    rw [exact_producer e found]
    exact Part.mem_some _
  obtain ⟨budget,searchTape,stopped,decoded⟩ :=
    ((word_halt_value wire packet).2.1 w).mp emits
  change run table budget start = some (.inr (true,searchTape)) at stopped
  have valid : start.Valid 6 := by
    unfold start initialConfig
    exact encode_config_valid _ _ _
  obtain ⟨writes,_,_,_,profile,_,_⟩ :=
    ResourceBounds.halt_cost table budget start valid true searchTape stopped
  have certificate :
      (readValue searchTape).bind (TypedSKProofWire.decode Γ A) = some (root,e) := by
    rw [decoded, Option.bind_some]
    exact (TypedSKProofWire.decode_exact _ _ _ _ _).mpr rfl
  obtain ⟨earlier,verifyTape,verified,_,answer⟩ := first_budget_spec (verify e)
  change observation verifyTape = some (TypedSKExecutableAcceptance.accept Γ root A e) at answer
  rw [accepted] at answer
  refine ⟨e,writes,searchTape,verifyTape,certificate,?_,earlier,verified,answer⟩
  intro fuel
  have agrees : CircuitTick.circuitRun fuel start = run table fuel start :=
    (word_halt_value wire packet).2.2.2.1 fuel
  exact ⟨profile fuel,agrees.trans (profile fuel)⟩

#print axioms exact_producer
#print axioms handoff

end Roadmap45.PreparedPositiveHandoff
