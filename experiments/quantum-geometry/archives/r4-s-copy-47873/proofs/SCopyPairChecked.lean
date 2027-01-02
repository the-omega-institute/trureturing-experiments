import SCopyPairInterface
import SCopyK2Exact
import LedgerJoin

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.PairChecked

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (accept)
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSKSixStateAcceptance (pack unpack table initial observation)
open TypedSKSixStateEquivalence (firstBudget)
open Roadmap45.R4SCopy.Request (request)

theorem checking_profile : CheckingProfile :=
  Roadmap45.R4SCopy.K2Long.checking_all_budgets

theorem normalizing_profile : NormalizingProfile := by
  intro fuel
  have actual := Roadmap45.SCopyMovement.s_copy_exact fuel
  have input : Roadmap45.SCopyMovement.copyWord = Roadmap45.R4SCopy.copyWord :=
    Roadmap45.SCopyMovement.original_input_identity
  have tape : Roadmap45.SCopyMovement.captured = Roadmap45.R4SCopy.Captured.captured := rfl
  rw [input, tape] at actual
  exact actual

theorem accepted_exact :
    accept request.context request.subject request.declared request.evidence = .ok () :=
  accepted checking_profile normalizing_profile

theorem short_check_fault :
    accept request.context request.subject request.declared
      { request.evidence with checkingFuel := 1059361 } = .error (.checkRun .fuel) :=
  check_short_one checking_profile

theorem short_normalize_fault :
    accept request.context request.subject request.declared
      { request.evidence with evaluationFuel := 5931549 } = .error (.evaluationRun .fuel) :=
  normalize_short_one checking_profile normalizing_profile


theorem original_six_state_accepts :
    (∀ fuel < firstBudget request, run table fuel (initial request) = none) ∧
    ∃ out, run table (firstBudget request) (initial request) = some (.inr (true,out)) ∧
      CircuitTick.circuitRun (firstBudget request) (initial request) = some (.inr (true,out)) ∧
      observation out = some (.ok ()) :=
  outer_result checking_profile normalizing_profile

#print axioms checking_profile
#print axioms normalizing_profile
#print axioms accepted_exact
#print axioms short_check_fault
#print axioms short_normalize_fault
#print axioms original_six_state_accepts

end Roadmap45.R4SCopy.PairChecked
