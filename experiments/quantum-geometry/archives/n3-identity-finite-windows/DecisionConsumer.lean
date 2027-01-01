import D5.S0.Rewriting.TypedSKProofEvidence
import D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateEquivalence

set_option autoImplicit false

namespace N3DecisionConsumer

open D5.S0.Computability.WordNetwork (run Tape)
open D5.S0.Rewriting.TypedSK (Ty Term HasType identity)
open D5.S0.Rewriting.TypedSKProofAcceptance (Evidence Failure)
open D5.S0.Rewriting.TypedSKProofSearch (search search_iff_derives)
open D5.S0.Rewriting.TypedSKProofEvidence (extract extract_valid extract_iff_search)
open D5.S0.Rewriting.TypedSKExecutableAcceptance (accept accept_sound)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance
  (Request table initial observation run_correct run_witness)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateEquivalence
  (derives_iff_six_state accepts_request_iff)
open D5.S3.Quantum.Algebra.AffineWalsh

def AcceptedAt (Γ : List Ty) (A : Ty) (t : Term) (e : Evidence)
    (budget : Nat) (tape : Tape) : Prop :=
  run table budget (initial ⟨Γ, t, A, e⟩) = some (.inr (true, tape)) ∧
    observation tape = some (.ok ())

theorem search_true_iff (Γ : List Ty) (A : Ty) :
    search Γ A = true ↔
      ∃ (t : Term) (e : Evidence) (budget : Nat) (tape : Tape),
        AcceptedAt Γ A t e budget tape :=
  (search_iff_derives Γ A).trans (derives_iff_six_state Γ A)

theorem search_false_iff (Γ : List Ty) (A : Ty) :
    search Γ A = false ↔
      ∀ (t : Term) (e : Evidence) (budget : Nat) (tape : Tape),
        ¬ AcceptedAt Γ A t e budget tape := by
  constructor
  · intro no t e budget tape accepted
    have yes := (search_true_iff Γ A).mpr ⟨t, e, budget, tape, accepted⟩
    rw [no] at yes
    contradiction
  · intro excluded
    cases result : search Γ A with
    | false => rfl
    | true =>
      obtain ⟨t, e, budget, tape, accepted⟩ := (search_true_iff Γ A).mp result
      exact (excluded t e budget tape accepted).elim

theorem false_request_reports_error (Γ : List Ty) (A : Ty)
    (no : search Γ A = false) (t : Term) (e : Evidence) :
    ∃ (budget : Nat) (tape : Tape) (reason : Failure),
      run table budget (initial ⟨Γ, t, A, e⟩) = some (.inr (true, tape)) ∧
      CircuitTick.circuitRun budget (initial ⟨Γ, t, A, e⟩) = some (.inr (true, tape)) ∧
      observation tape = some (.error reason) := by
  obtain ⟨budget, tape, stopped, circuit, observed⟩ := run_witness ⟨Γ, t, A, e⟩
  change observation tape = some (accept Γ t A e) at observed
  cases verdict : accept Γ t A e with
  | error reason => exact ⟨budget, tape, reason, stopped, circuit, observed.trans (congrArg some verdict)⟩
  | ok value =>
    cases value
    have okRead := observed.trans (congrArg some verdict)
    exact ((search_false_iff Γ A).mp no t e budget tape ⟨stopped, okRead⟩).elim
def extractedRequest (Γ : List Ty) (A : Ty) : Option Request :=
  (extract Γ A).map fun (t, e) => ⟨Γ, t, A, e⟩

theorem extracted_term_replays (Γ : List Ty) (A : Ty) (t : Term) (e : Evidence)
    (found : extract Γ A = some (t, e)) :
    extractedRequest Γ A = some ⟨Γ, t, A, e⟩ ∧ HasType Γ t A ∧
      ∃ budget tape, AcceptedAt Γ A t e budget tape ∧
        CircuitTick.circuitRun budget (initial ⟨Γ, t, A, e⟩) =
          some (.inr (true, tape)) := by
  have accepted := (extract_valid Γ A t e found).1
  have typed := (accept_sound Γ t A e accepted).1
  obtain ⟨budget, tape, stop, read⟩ := (accepts_request_iff ⟨Γ, t, A, e⟩).mpr accepted
  exact ⟨by simp [extractedRequest, found], typed, budget, tape, ⟨stop, read⟩,
    ((run_correct ⟨Γ, t, A, e⟩).1 budget).trans stop⟩

theorem search_true_extracts_request (Γ : List Ty) (A : Ty)
    (yes : search Γ A = true) :
    ∃ (t : Term) (e : Evidence),
      extract Γ A = some (t, e) ∧
      extractedRequest Γ A = some ⟨Γ, t, A, e⟩ ∧ HasType Γ t A ∧
      ∃ budget tape, AcceptedAt Γ A t e budget tape ∧
        CircuitTick.circuitRun budget (initial ⟨Γ, t, A, e⟩) =
          some (.inr (true, tape)) := by
  obtain ⟨⟨t, e⟩, found⟩ := (extract_iff_search Γ A).mpr yes
  exact ⟨t, e, found, extracted_term_replays Γ A t e found⟩

private def atom0 : Ty := .atom 0
private def arrowId : Ty := .arr atom0 atom0

theorem empty_atom_excludes (t : Term) (e : Evidence) (budget : Nat) (tape : Tape) :
    ¬ AcceptedAt [] atom0 t e budget tape :=
  (search_false_iff [] atom0).mp (by decide +kernel) t e budget tape

theorem empty_identity_accepting :
    ∃ (t : Term) (e : Evidence) (budget : Nat) (tape : Tape),
      AcceptedAt [] arrowId t e budget tape :=
  (search_true_iff [] arrowId).mp (by decide +kernel)

private theorem identity_zero_fuel_rejected :
    accept [] (identity atom0) arrowId ⟨0, 0, identity atom0⟩ =
      .error (.checkRun .fuel) := rfl

theorem rejected_submission_and_accepting_request :
    (∀ budget tape,
      ¬ AcceptedAt [] arrowId (identity atom0) ⟨0, 0, identity atom0⟩ budget tape) ∧
    (∃ (t : Term) (e : Evidence) (budget : Nat) (tape : Tape),
      AcceptedAt [] arrowId t e budget tape) := by
  refine ⟨?_, empty_identity_accepting⟩
  intro budget tape accepted
  have source := (accepts_request_iff ⟨[], identity atom0, arrowId, ⟨0,0,identity atom0⟩⟩).mp
    ⟨budget, tape, accepted.1, accepted.2⟩
  change accept [] (identity atom0) arrowId ⟨0, 0, identity atom0⟩ = .ok () at source
  rw [identity_zero_fuel_rejected] at source
  contradiction

#eval (search [] atom0, search [] arrowId)
#print axioms search_true_iff
#print axioms search_false_iff
#print axioms false_request_reports_error
#print axioms extractedRequest
#print axioms extracted_term_replays
#print axioms search_true_extracts_request
#print axioms empty_atom_excludes
#print axioms empty_identity_accepting
#print axioms rejected_submission_and_accepting_request

end N3DecisionConsumer
