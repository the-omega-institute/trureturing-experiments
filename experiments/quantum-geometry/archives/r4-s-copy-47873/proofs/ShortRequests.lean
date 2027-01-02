import PrefixTransfer
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace R5.ShortIdentity
open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open TypedSKCodec (Bits encodeInput encodeResult)
open TypedSKValueCodec (RunResult packRun packInput)
open TypedSKProofAcceptance (Failure Target readRun)
open TypedSKExecutableAcceptance (accept checkingTarget normalizingTarget)
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSKSixStateAcceptance
  (Request initial table pack unpack request_exact observation check_short_circuit programWithEvaluator)
open TypedSKSixStateEquivalence (firstBudget first_budget_spec)
open BiTagSixStateUniversal (readValue)
open Nat.Partrec (Code)
open ClosedAtomBoundary (controlRequest)
open private readOutcome from D5.S0.Rewriting.TypedSKProofAcceptance
open private failureCode classify decode_encode exact_result verifierEval verifierCode known
  requestCode evalResult from D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance

def shortCheck : Request :=
  { controlRequest with evidence := { controlRequest.evidence with checkingFuel := 222528 } }

def shortEval : Request :=
  { controlRequest with evidence := { controlRequest.evidence with evaluationFuel := 155970 } }

def checkRaw : Nat := 49484623811878507727187998500409668959428232368904559810926270468699693595781145663660523902611273633651828269964273715233896799577260181230415116362460276908183624240946054946799661999952721479928975419274163816784952532618834692959624134049463418292319006093474840863041514121758490767
def evalRaw : Nat := 49484623811878507727187998500409668959428232368904559810926270468699693595781145663660523902611273633651828269964273715233896799577260181230414671459667245088668942368053781320691757435716016914512441593629564928405048453983804238051882356991057349806737746950943695083962850643511211715

theorem exactRaw :
    checkRaw = pack shortCheck ∧ evalRaw = pack shortEval ∧
    checkRaw.size = 953 ∧ evalRaw.size = 953 ∧ checkRaw ≠ evalRaw ∧
    unpack checkRaw = some shortCheck ∧ unpack evalRaw = some shortEval := by
  have hc : checkRaw = pack shortCheck := by decide +kernel
  have he : evalRaw = pack shortEval := by decide +kernel
  exact ⟨hc, he, by decide +kernel, by decide +kernel, by decide +kernel,
    (request_exact _ _).mpr hc, (request_exact _ _).mpr he⟩

def inputWord (r : Request) : Bits := encodeInput r.context r.subject
def typeFrame (r : Request) : Bits := encodeResult (.accepted r.declared)
def normalFrame (r : Request) : Bits := encodeInput r.context r.evidence.normal

theorem sameSourceStarts :
    checkingTarget.initial (inputWord shortCheck) =
      checkingTarget.initial (inputWord shortEval) ∧
    normalizingTarget.initial (inputWord shortCheck) =
      normalizingTarget.initial (inputWord shortEval) :=
  ⟨rfl, rfl⟩

def checkRead (r : Request) : RunResult :=
  readRun checkingTarget r.evidence.checkingFuel (inputWord r)

def evalRead (r : Request) : RunResult :=
  readRun normalizingTarget r.evidence.evaluationFuel (inputWord r)

def sourceVerdict (r : Request) := accept r.context r.subject r.declared r.evidence
def sourceCode (r : Request) := failureCode (sourceVerdict r)

def checkFuel : Failure := .checkRun .fuel
def evalFuel : Failure := .evaluationRun .fuel

private theorem originalBranches (r : Request) :
    sourceVerdict r =
    match checkRead r with
    | .error why => .error (.checkRun why)
    | .ok (false, _) => .error .checkRejected
    | .ok (true, bits) =>
        if bits = typeFrame r then
          match evalRead r with
          | .error why => .error (.evaluationRun why)
          | .ok (false, _) => .error .evaluationRejected
          | .ok (true, bits) =>
              if bits = normalFrame r then .ok () else .error .normalFormMismatch
        else .error .typeResultMismatch := rfl

theorem failed_check_iff (r : Request) :
    sourceVerdict r = .error checkFuel ↔ checkRead r = .error .fuel := by
  rw [originalBranches]
  cases checkRead r with
  | error why => simp [checkFuel]
  | ok payload =>
    obtain ⟨decision, bits⟩ := payload
    cases decision
    · simp [checkFuel]
    · by_cases h : bits = typeFrame r
      · simp only [h, ite_true]
        cases evalRead r with
        | error why => simp [checkFuel]
        | ok value =>
          obtain ⟨b, out⟩ := value
          cases b
          · simp [checkFuel]
          · by_cases done : out = normalFrame r <;> simp [done, checkFuel]
      · simp [h, checkFuel]

theorem failed_eval_iff (r : Request) :
    sourceVerdict r = .error evalFuel ↔
      checkRead r = .ok (true, typeFrame r) ∧ evalRead r = .error .fuel := by
  rw [originalBranches]
  cases checkRead r with
  | error why => simp [evalFuel]
  | ok payload =>
    obtain ⟨decision, bits⟩ := payload
    cases decision
    · simp [evalFuel]
    · by_cases h : bits = typeFrame r
      · simp [h, evalFuel]
        cases evalRead r with
        | error why => simp
        | ok value =>
          obtain ⟨b, out⟩ := value
          cases b
          · simp
          · by_cases done : out = normalFrame r <;> simp [done]
      · simp [h, evalFuel]

private theorem failureCode_injective : Function.Injective failureCode := by
  intro a b eq
  have matchTag := congrArg classify eq
  rw [decode_encode, decode_encode] at matchTag
  exact Option.some.inj matchTag

theorem check_code_exact (r : Request) (h : sourceCode r = 1) :
    sourceVerdict r = .error checkFuel :=
  failureCode_injective (h.trans (show failureCode (.error checkFuel) = 1 from rfl).symm)

theorem eval_code_exact (r : Request) (h : sourceCode r = 7) :
    sourceVerdict r = .error evalFuel :=
  failureCode_injective (h.trans (show failureCode (.error evalFuel) = 7 from rfl).symm)

theorem input_fuel_iff {states : Nat} (target : Target states) (b : Nat) (w : Bits) :
    readRun target b w = .error .fuel ↔
      run target.program b (target.initial w) = none := by
  unfold readRun
  cases run target.program b (target.initial w) with
  | none => simp [readOutcome]
  | some result =>
    cases result with
    | inl fault => simp [readOutcome]
    | inr pair =>
      obtain ⟨d, t⟩ := pair
      cases h : decodeTape t <;> simp [readOutcome, h]

theorem skip_evaluator (r : Request) (observed : sourceCode r = 1) (replacement : Code) :
    (programWithEvaluator replacement).eval (pack r) =
      (programWithEvaluator (TypedSKRunCode.compile normalizingTarget)).eval (pack r) := by
  have first := (failed_check_iff r).mp (check_code_exact r observed)
  apply check_short_circuit
  change checkRead r ≠ .ok (true, typeFrame r)
  rw [first]
  intro impossible
  cases impossible

theorem takes_evaluator (r : Request) (observed : sourceCode r = 7) (replacement : Code) :
    (programWithEvaluator replacement).eval (pack r) =
      (replacement.eval (packInput (inputWord r, r.evidence.evaluationFuel))).map
        (fun raw => evalResult raw (normalFrame r)) := by
  have first := ((failed_eval_iff r).mp (eval_code_exact r observed)).1
  rcases r with ⟨Γ,t,a,e⟩
  change readRun checkingTarget e.checkingFuel (encodeInput Γ t) =
    .ok (true, encodeResult (.accepted a)) at first
  change (verifierCode (TypedSKRunCode.compile checkingTarget) replacement).eval
      (requestCode (encodeInput Γ t) e.checkingFuel e.evaluationFuel
        (encodeResult (.accepted a)) (encodeInput Γ e.normal)) =
    (replacement.eval (packInput (encodeInput Γ t, e.evaluationFuel))).map
      (fun raw => evalResult raw (encodeInput Γ e.normal))
  rw [verifierEval]
  simp [first, known]

theorem two_actual_source_sites
    (checkObserved : sourceCode shortCheck = 1)
    (evalObserved : sourceCode shortEval = 7) :
    run checkingTarget.program 222528 (checkingTarget.initial (inputWord shortCheck)) = none ∧
    checkRead shortEval = .ok (true, typeFrame shortEval) ∧
    run normalizingTarget.program 155970 (normalizingTarget.initial (inputWord shortEval)) = none := by
  have hc := (failed_check_iff shortCheck).mp (check_code_exact shortCheck checkObserved)
  obtain ⟨fullCheck, hn⟩ := (failed_eval_iff shortEval).mp (eval_code_exact shortEval evalObserved)
  exact ⟨(input_fuel_iff _ _ _).mp hc, fullCheck, (input_fuel_iff _ _ _).mp hn⟩

private theorem numericReadout (tape : Tape) (v : Except Failure Unit)
    (seen : observation tape = some v) : readValue tape = some (failureCode v) := by
  unfold observation at seen
  cases h : readValue tape with
  | none =>
    rw [h] at seen
    cases seen
  | some n =>
    rw [h] at seen
    change classify n = some v at seen
    exact congrArg some ((exact_result _ _).mp seen)

def ExactOuter (r : Request) (v : Failure) (code : Nat) : Prop :=
  (∀ n < firstBudget r, run table n (initial r) = none) ∧
  ∃ out : Tape,
    run table (firstBudget r) (initial r) = some (.inr (true, out)) ∧
    CircuitTick.circuitRun (firstBudget r) (initial r) = some (.inr (true, out)) ∧
    observation out = some (.error v) ∧ readValue out = some code

private theorem first_exact_outer (r : Request) (v : Failure) (code : Nat)
    (source : sourceVerdict r = .error v)
    (numeric : failureCode (.error v) = code) : ExactOuter r v code := by
  obtain ⟨early, out, stopped, circuit, seen⟩ := first_budget_spec r
  change observation out = some (sourceVerdict r) at seen
  have got := seen.trans (congrArg some source)
  exact ⟨early, out, stopped, circuit, got,
    (numericReadout out (.error v) got).trans (congrArg some numeric)⟩

theorem two_exact_outer_outcomes
    (checkObserved : sourceCode shortCheck = 1)
    (evalObserved : sourceCode shortEval = 7) :
    ExactOuter shortCheck checkFuel 1 ∧ ExactOuter shortEval evalFuel 7 :=
  ⟨first_exact_outer _ _ _ (check_code_exact shortCheck checkObserved) rfl,
    first_exact_outer _ _ _ (eval_code_exact shortEval evalObserved) rfl⟩

#print axioms exactRaw
#print axioms skip_evaluator
#print axioms takes_evaluator
#print axioms two_actual_source_sites
#print axioms two_exact_outer_outcomes
end R5.ShortIdentity
