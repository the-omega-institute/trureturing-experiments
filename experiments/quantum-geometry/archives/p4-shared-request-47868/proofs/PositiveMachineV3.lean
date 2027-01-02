import PositiveRequest
import D5.S3.Quantum.Algebra.AffineWalsh.TypedSKProofWireBounds
import D5.S3.Quantum.Algebra.AffineWalsh.AxisTapeUniversal
import D5.S0.Computability.WordNetwork.ResourceBounds

set_option autoImplicit false
namespace Roadmap45.Discovery
open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSK (Ty Term)
open TypedSKProofSearch (search)
open TypedSKGoalCodec (encode)
open TypedSKProofAcceptance (Evidence)
open TypedSKSixStateAcceptance (table initial observation pack unpack Request)
open TypedSKSixStateEquivalence (firstBudget first_budget_spec)
open TypedSKProofWireBounds (MachinePeak request wireBounds)
open BiTagSixStateUniversal (initialConfig readValue word_halt_value)
open CircuitTick (circuitRun)
open AxisTapeUniversal (initialLane runLane)

def originalRead (Γ : List Ty) (a : Ty) (s : Tape) : Option Nat :=
  (readValue s).bind fun code =>
    (TypedSKGoalCodec.decode (encode Γ a)).bind fun z =>
      (TypedSKProofWire.decode z.1 z.2 code).map fun payload =>
        pack (request z.1 z.2 payload)

def fullRun (p : Nat.Partrec.Code) (x : Nat) (writes : Nat) (out : Tape) : Prop :=
  ∀ k, let result := if writes < k then some (.inr (true,out)) else none
       run table k (initialConfig p x) = result ∧
       circuitRun k (initialConfig p x) = result ∧
       runLane k (initialLane p x) = result

theorem physical (p : Nat.Partrec.Code) (x k : Nat) (out : Tape)
    (returned : run table k (initialConfig p x) = some (.inr (true,out))) :
    ∃ writes, fullRun p x writes out ∧
      ∀ i mid, Advances table i (initialConfig p x) mid → i ≤ writes ∧ mid.tape.size ≤ out.size := by
  have valid : (initialConfig p x).Valid 6 := encode_config_valid _ _ _
  obtain ⟨w,_,_,_,profile,_,peak⟩ := ResourceBounds.halt_cost table k _ valid true out returned
  exact ⟨w,fun n => ⟨profile n, ((word_halt_value p x).2.2.2.1 n).trans (profile n),
    (AxisTapeUniversal.run_lane_eq_run n _ _ valid ⟨0,rfl,rfl⟩).trans (profile n)⟩,peak⟩

private theorem verifier_lane (r : Request) (fuel : Nat) :
    runLane fuel (AxisTapeFeedback.initialLane 0 (initial r).tape) =
      run table fuel (initial r) := by
  have valid : (initial r).Valid 6 := by
    exact encode_config_valid biTagReference (by decide)
      (BiTagInput.load (BiTagUniversalReduction.translate
        (TypedSKSixStateAcceptance.programWithEvaluator
          (TypedSKRunCode.compile TypedSKExecutableAcceptance.normalizingTarget)) (pack r)))
  exact AxisTapeUniversal.run_lane_eq_run fuel _ _ valid ⟨0, rfl, rfl⟩

theorem delivery (Γ : List Ty) (a : Ty) (ok : search Γ a = true) :
    ∃ (t : Term) (e : Evidence) (wire writes : Nat) (s v : Tape),
      let r := request Γ a (t,e)
      let limits := wireBounds Γ a wire.size
      fullRun positive (encode Γ a) writes s ∧
      readValue s = some wire ∧
      TypedSKProofWire.decode Γ a wire = some (t,e) ∧
      originalRead Γ a s = some (pack r) ∧
      (originalRead Γ a s).bind unpack = some r ∧
      (∀ k < firstBudget r, run table k (initial r) = none) ∧
      run table (firstBudget r) (initial r) = some (.inr (true,v)) ∧
      circuitRun (firstBudget r) (initial r) = some (.inr (true,v)) ∧
      runLane (firstBudget r) (AxisTapeFeedback.initialLane 0 (initial r).tape) = some (.inr (true,v)) ∧
      Nonempty (MachinePeak table (initial r) (firstBudget r) limits.1 limits.2 v) ∧
      observation v = some (.ok ()) := by
  obtain ⟨t,e,wire,computed,decoded,accepted⟩ := search_positive Γ a ok
  have seen : wire ∈ positive.eval (encode Γ a) := by rw [computed]; exact Part.mem_some _
  obtain ⟨k,s,halt,read⟩ := ((word_halt_value positive (encode Γ a)).2.1 wire).mp seen
  obtain ⟨writes,profile,_⟩ := physical positive (encode Γ a) k s halt
  let r := request Γ a (t,e)
  have exactInput : TypedSKGoalCodec.decode (encode Γ a) = some (Γ,a) :=
    (TypedSKGoalCodec.decode_exact _ _ _).mpr rfl
  have loaded : originalRead Γ a s = some (pack r) := by
    rw [originalRead, read, Option.bind_some, exactInput, Option.bind_some, decoded]
    rfl
  obtain ⟨v,peak,_,obs⟩ :=
    TypedSKProofWireBounds.decoded_terminal Γ a wire.size wire t e (Nat.lt_size_self _) decoded
  rw [accepted] at obs
  obtain ⟨early,endTape,stop,against,_⟩ := first_budget_spec r
  have same : endTape = v := by
    obtain ⟨p⟩ := peak
    have covered := p.bounded_run
    have valid : (initial r).Valid 6 := by
      exact encode_config_valid biTagReference (by decide)
        (BiTagInput.load (BiTagUniversalReduction.translate
          (TypedSKSixStateAcceptance.programWithEvaluator
            (TypedSKRunCode.compile TypedSKExecutableAcceptance.normalizingTarget)) (pack r)))
    obtain ⟨steps,_,_,_,both,_,_⟩ :=
      ResourceBounds.halt_cost table (firstBudget r) _ valid true endTape stop
    have result := both (wireBounds Γ a wire.size).1
    change run table (wireBounds Γ a wire.size).1 (initial r) = some (.inr (true,v)) at covered
    rw [covered] at result
    split at result
    · cases result; rfl
    · cases result
  subst endTape
  have axis := verifier_lane r (firstBudget r)
  exact ⟨t,e,wire,writes,s,v,profile,read,decoded,loaded,
    by rw [loaded, Option.bind_some]; exact (TypedSKSixStateAcceptance.request_exact _ _).mpr rfl,
    early,stop,against,axis.trans stop,peak,obs⟩

#print axioms delivery
end Roadmap45.Discovery
