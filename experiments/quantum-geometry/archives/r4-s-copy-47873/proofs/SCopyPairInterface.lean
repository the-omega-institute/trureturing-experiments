import SCopyK2Numerical

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.PairChecked

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (accept checkingTarget normalizingTarget)
open D5.S0.Rewriting.TypedSKProofAcceptance (readRun Evidence Failure)
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSKSixStateAcceptance (table initial observation)
open TypedSKSixStateEquivalence (firstBudget)
open Roadmap45.R4SCopy (copyWord)
open Roadmap45.R4SCopy.Request (request initialChecker desiredTypeFrame)
open Roadmap45.R4SCopy.K2Capture (capturedK2 combine_captured)

def CheckingProfile : Prop :=
  ∀ fuel, run checkingTarget.program fuel initialChecker =
    if fuel < 1059362 then none else some (.inr (true, capturedK2))

def NormalizingProfile : Prop :=
  ∀ fuel, run normalizingTarget.program fuel (normalizingTarget.initial copyWord) =
    if fuel < 5931550 then none else some (.inr (true, Roadmap45.R4SCopy.Captured.captured))

theorem accepted (checking : CheckingProfile) (normalizing : NormalizingProfile) :
    accept request.context request.subject request.declared request.evidence = .ok () := by
  have check := checking 1059362
  have normalize := normalizing 5931550
  rw [ite_eq_right (Nat.lt_irrefl 1059362)] at check
  rw [ite_eq_right (Nat.lt_irrefl 5931550)] at normalize
  exact combine_captured check normalize

private theorem rejected_checking_fuel (Γ : List D5.S0.Rewriting.TypedSK.Ty)
    (t : D5.S0.Rewriting.TypedSK.Term) (a : D5.S0.Rewriting.TypedSK.Ty) (e : Evidence)
    (short : readRun checkingTarget e.checkingFuel
      (D5.S0.Rewriting.TypedSKCodec.encodeInput Γ t) = .error .fuel) :
    accept Γ t a e = .error (.checkRun .fuel) := by
  simp only [accept, D5.S0.Rewriting.TypedSKProofAcceptance.accept, short]

private theorem rejected_evaluation_fuel (Γ : List D5.S0.Rewriting.TypedSK.Ty)
    (t : D5.S0.Rewriting.TypedSK.Term) (a : D5.S0.Rewriting.TypedSK.Ty) (e : Evidence)
    (matchCheck : readRun checkingTarget e.checkingFuel
      (D5.S0.Rewriting.TypedSKCodec.encodeInput Γ t) = .ok
        (true, D5.S0.Rewriting.TypedSKCodec.encodeResult (.accepted a)))
    (short : readRun normalizingTarget e.evaluationFuel
      (D5.S0.Rewriting.TypedSKCodec.encodeInput Γ t) = .error .fuel) :
    accept Γ t a e = .error (.evaluationRun .fuel) := by
  simp only [accept, D5.S0.Rewriting.TypedSKProofAcceptance.accept, matchCheck, ite_true, short]

theorem check_short_one (checking : CheckingProfile) :
    accept request.context request.subject request.declared
      { request.evidence with checkingFuel := 1059361 } = .error (.checkRun .fuel) := by
  have short := Roadmap45.R4SCopy.K2Long.read_from_profile checking 1059361
  rw [ite_eq_left (by decide : 1059361 < 1059362)] at short
  exact rejected_checking_fuel request.context request.subject request.declared _ short

theorem normalize_short_one (checking : CheckingProfile) (normalizing : NormalizingProfile) :
    accept request.context request.subject request.declared
      { request.evidence with evaluationFuel := 5931549 } = .error (.evaluationRun .fuel) := by
  have passed := Roadmap45.R4SCopy.K2Long.read_from_profile checking 1059362
  rw [ite_eq_right (Nat.lt_irrefl 1059362)] at passed
  have normRun := normalizing 5931549
  rw [ite_eq_left (by decide : 5931549 < 5931550)] at normRun
  have short : readRun normalizingTarget 5931549 copyWord = .error .fuel := by
    unfold readRun
    rw [normRun]
    rfl
  exact rejected_evaluation_fuel request.context request.subject request.declared _ passed short

theorem outer_result (checking : CheckingProfile) (normalizing : NormalizingProfile) :
    (∀ fuel < firstBudget request, run table fuel (initial request) = none) ∧
    ∃ out, run table (firstBudget request) (initial request) = some (.inr (true,out)) ∧
      CircuitTick.circuitRun (firstBudget request) (initial request) = some (.inr (true,out)) ∧
      observation out = some (.ok ()) :=
  Roadmap45.R4SCopy.Request.outer_symbolic (accepted checking normalizing)

#print axioms accepted
#print axioms check_short_one
#print axioms normalize_short_one
#print axioms outer_result

end Roadmap45.R4SCopy.PairChecked
