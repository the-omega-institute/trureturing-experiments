import D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateEquivalence

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open TypedSK
open TypedSKProofAcceptance (Evidence Failure)
open TypedSKExecutableAcceptance (accept)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateEquivalence

private def atom0 : Ty := .atom 0
private def term := identity atom0
private def claim := Ty.arr atom0 atom0
private def evidence : Evidence := ⟨222529, 155971, term⟩

example : HasType [] term claim := (infer_iff [] term claim).mp rfl

example : ∃ (e : Evidence) (budget : Nat) (tape : Tape),
    run table budget (initial ⟨[], term, claim, e⟩) = some (.inr (true, tape)) ∧
    observation tape = some (.ok ()) :=
  (accepts_iff_type [] term claim).mpr ((infer_iff [] term claim).mp rfl)

private def label : Except Failure Unit → String
  | .ok () => "accepted"
  | .error .typeResultMismatch => "type mismatch"
  | .error .normalFormMismatch => "normal form mismatch"
  | .error (.checkRun .fuel) => "checker fuel"
  | .error (.evaluationRun .fuel) => "normalizer fuel"
  | .error _ => "other error"

#eval label (accept [] term claim evidence)
#eval label (accept [] term atom0 evidence)
#eval label (accept [] term claim { evidence with normal := .var 0 })
#eval label (accept [] term claim { evidence with checkingFuel := 222528 })
#eval label (accept [] term claim { evidence with evaluationFuel := 155970 })

#print axioms first_budget_spec
#print axioms accepts_request_iff
#print axioms accepts_iff_type
#print axioms derives_iff_six_state
