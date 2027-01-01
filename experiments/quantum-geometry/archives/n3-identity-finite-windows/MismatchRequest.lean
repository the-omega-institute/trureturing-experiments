import ShortRequests
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace R5.BadIdentityNormal
open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open TypedSKCodec (Bits encodeInput encodeResult)
open TypedSKValueCodec (packInput)
open TypedSKProofAcceptance (readRun)
open TypedSKExecutableAcceptance (checkingTarget normalizingTarget)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance
  (Request initial table pack unpack request_exact observation programWithEvaluator)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateEquivalence
  (AcceptsWith accepts_request_iff)
open ClosedAtomBoundary (controlRequest)
open R5.ShortIdentity (inputWord typeFrame normalFrame checkRead evalRead sourceVerdict ExactOuter)
open Nat.Partrec (Code)
open private originalBranches first_exact_outer from ShortRequests
open private requestCode verifierCode verifierEval fixedProgram fixed_eval known evalResult failureCode
  from D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance

def wrongRequest : Request :=
  { controlRequest with evidence := { controlRequest.evidence with normal := .var 0 } }

def wrongRaw : Nat := pack wrongRequest

theorem exact_request :
    wrongRequest =
      (⟨[], TypedSK.closedIdentity, .arr (.atom 0) (.atom 0), ⟨222529,155971,.var 0⟩⟩ : Request) ∧
    unpack wrongRaw = some wrongRequest ∧ wrongRaw ≠ pack controlRequest :=
  ⟨rfl, (request_exact _ _).mpr rfl, by decide +kernel⟩

theorem frames :
    inputWord wrongRequest = inputWord controlRequest ∧
    typeFrame wrongRequest = typeFrame controlRequest ∧
    normalFrame wrongRequest = [true,true,false,false,true,false,false] ∧
    inputWord wrongRequest ≠ normalFrame wrongRequest :=
  ⟨rfl,rfl,rfl, by decide +kernel⟩

theorem same_source_runs :
    checkRead wrongRequest = checkRead controlRequest ∧
    evalRead wrongRequest = evalRead controlRequest :=
  ⟨rfl,rfl⟩

private theorem mismatch_iff (r : Request) :
    sourceVerdict r = .error .normalFormMismatch ↔
      checkRead r = .ok (true, typeFrame r) ∧
      ∃ bits, evalRead r = .ok (true, bits) ∧ bits ≠ normalFrame r := by
  rw [originalBranches]
  cases checkRead r with
  | error _ => simp
  | ok answer =>
    obtain ⟨d, bits⟩ := answer
    cases d
    · simp
    · by_cases t : bits = typeFrame r
      · simp only [t, ite_true, true_and]
        cases evalRead r with
        | error _ => simp
        | ok eval =>
          obtain ⟨accepted, out⟩ := eval
          cases accepted
          · simp
          · by_cases same : out = normalFrame r
            · simp [same]
            · simp [same]
      · simp [t]

theorem passes_both_original_slots
    (observed : sourceVerdict wrongRequest = .error .normalFormMismatch) :
    checkRead wrongRequest = .ok (true, typeFrame wrongRequest) ∧
    ∃ out, evalRead wrongRequest = .ok (true, out) ∧ out ≠ normalFrame wrongRequest :=
  (mismatch_iff wrongRequest).mp observed

theorem original_checker_slot :
    wrongRaw.unpair.1 = packInput (inputWord wrongRequest,222529) := by
  simp only [wrongRaw, pack, Nat.unpair_pair]
  rfl

theorem original_evaluator_slot
    (observed : sourceVerdict wrongRequest = .error .normalFormMismatch)
    (replacement : Code) :
    (programWithEvaluator replacement).eval wrongRaw =
      (replacement.eval (packInput (inputWord wrongRequest,155971))).map
        (fun z => evalResult z (normalFrame wrongRequest)) := by
  have checked := (passes_both_original_slots observed).1
  change readRun checkingTarget 222529 (inputWord wrongRequest) =
    .ok (true, typeFrame wrongRequest) at checked
  change (verifierCode (TypedSKRunCode.compile checkingTarget) replacement).eval
    (requestCode (inputWord wrongRequest) 222529 155971
      (typeFrame wrongRequest) (normalFrame wrongRequest)) = _
  rw [verifierEval]
  simp [checked, known]

theorem numeric_verdict (observed : sourceVerdict wrongRequest = .error .normalFormMismatch) :
    fixedProgram.eval wrongRaw = Part.some 12 := by
  change fixedProgram.eval (requestCode (inputWord wrongRequest) 222529 155971
    (typeFrame wrongRequest) (normalFrame wrongRequest)) = _
  have e := fixed_eval wrongRequest.context wrongRequest.subject wrongRequest.declared
    wrongRequest.evidence
  change fixedProgram.eval (requestCode (inputWord wrongRequest) 222529 155971
    (typeFrame wrongRequest) (normalFrame wrongRequest)) = _ at e
  rw [e]
  change Part.some (failureCode (sourceVerdict wrongRequest)) = _
  rw [observed]
  rfl

theorem first_outer_with_code_12
    (observed : sourceVerdict wrongRequest = .error .normalFormMismatch) :
    ExactOuter wrongRequest .normalFormMismatch 12 :=
  first_exact_outer wrongRequest .normalFormMismatch 12 observed rfl

theorem this_request_rejected
    (observed : sourceVerdict wrongRequest = .error .normalFormMismatch) :
    ¬ AcceptsWith observation wrongRequest := by
  intro acceptance
  have yes := (accepts_request_iff wrongRequest).mp acceptance
  change sourceVerdict wrongRequest = .ok () at yes
  rw [observed] at yes
  cases yes

#print axioms exact_request
#print axioms passes_both_original_slots
#print axioms original_checker_slot
#print axioms original_evaluator_slot
#print axioms numeric_verdict
#print axioms first_outer_with_code_12
#print axioms this_request_rejected
end R5.BadIdentityNormal
