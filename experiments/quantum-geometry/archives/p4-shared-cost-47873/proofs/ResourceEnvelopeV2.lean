import BatchVerificationV5
import PublicProduction

set_option autoImplicit false
namespace Roadmap45.Discovery.Batch

open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSK (Ty Term)
open TypedSKProofAcceptance (Evidence)
open TypedSKGoalCodec (encode decode)
open TypedSKProofSearch (search)
open TypedSKSixStateAcceptance (Request table initial observation pack unpack)
open TypedSKSixStateEquivalence (firstBudget first_budget_spec)
open TypedSKProofWireBounds (request)
open BiTagSixStateUniversal (initialConfig readValue)
open private row from BatchVerificationV5

def verifierRun (r : Request) (v : Tape) : Prop :=
  ∀ k, let expected := if firstBudget r ≤ k then some (.inr (true,v)) else none
       run table k (initial r) = expected ∧
       CircuitTick.circuitRun k (initial r) = expected ∧
       AxisTapeUniversal.runLane k (AxisTapeFeedback.initialLane 0 (initial r).tape) = expected

theorem verifier_profile (r : Request) (v : Tape)
    (first : run table (firstBudget r) (initial r) = some (.inr (true,v))) :
    verifierRun r v := by
  obtain ⟨early, t, atFirst, _, _⟩ := first_budget_spec r
  have same : t = v := by rw [first] at atFirst; cases atFirst; rfl
  subst t
  have valid : (initial r).Valid 6 :=
    encode_config_valid biTagReference (by decide)
      (BiTagInput.load (BiTagUniversalReduction.translate
        (TypedSKSixStateAcceptance.programWithEvaluator
          (TypedSKRunCode.compile TypedSKExecutableAcceptance.normalizingTarget)) (pack r)))
  obtain ⟨written, _, _, _, check, _, _⟩ :=
    ResourceBounds.halt_cost table (firstBudget r) _ valid true v first
  have exactFirst : firstBudget r = written + 1 := by
    have h := check (firstBudget r)
    rw [first] at h
    by_cases less : written < firstBudget r
    · have noEarlier : ¬ written + 1 < firstBudget r := by
        intro smaller
        have runOk := check (written + 1)
        rw [ite_eq_left (Nat.lt_succ_self _), early _ smaller] at runOk
        cases runOk
      omega
    · rw [ite_eq_right less] at h
      cases h
  intro k
  have result : run table k (initial r) =
      (if firstBudget r ≤ k then some (.inr (true,v)) else none) := by
    simpa only [exactFirst, Nat.succ_le_iff] using check k
  have circuit := (BiTagSixStateUniversal.word_halt_value
      (TypedSKSixStateAcceptance.programWithEvaluator
        (TypedSKRunCode.compile TypedSKExecutableAcceptance.normalizingTarget)) (pack r)).2.2.2.1 k
  exact ⟨result, circuit.trans result, (PublicProduction.verifier_lane r k).trans result⟩

def timeLimit (width : Nat) := searchBudget width + (verifier width).1
def cellLimit (width : Nat) := max (maxCells width) (verifier width).2

/-- Worst cases are computed separately over the legal input codes in the
width class. One copy of the first machine and then the second suffice. -/
theorem positive_budget (width : Nat) (Γ : List Ty) (a : Ty)
    (fit : encode Γ a < 2^width) (ok : search Γ a = true) :
    ∃ (t : Term) (e : Evidence) (w : Nat) (s v : Tape),
      let r := request Γ a (t,e)
      (originalRead Γ a s).bind unpack = some r ∧
      fullRun positive (encode Γ a) w s ∧
      verifierRun r v ∧
      observation v = some (.ok ()) ∧
      w + 1 + firstBudget r ≤ timeLimit width ∧
      max s.size v.size ≤ cellLimit width := by
  obtain ⟨t,e,wire,w,s,v,profile,read,decoded,loaded,linked,_,atFirst,_,_,_,seen⟩ :=
    delivery Γ a ok
  let r := request Γ a (t,e)
  obtain ⟨w',s',profile',searchEnough,atMax⟩ := at_bound width Γ a fit
  have expected := (profile (searchBudget width)).1
  rw [atMax] at expected
  have same : s' = s := by
    split at expected
    · cases expected; rfl
    · cases expected
  subst s'
  have late : w+1 ≤ searchBudget width := by
    have success := (profile (searchBudget width)).1
    rw [atMax] at success
    split at success
    · assumption
    · cases success
  obtain ⟨endTape,ret,fuel,space,_⟩ :=
    verification_bound width Γ a fit s r atMax linked
  have agree : endTape = v := by
    rw [atFirst] at ret
    cases ret
    rfl
  subst endTape
  have stops := verifier_profile r v atFirst
  have searchSize : s.size ≤ maxCells width := by
    obtain ⟨k,actual,run,bound,sz⟩ := search_bound width Γ a fit
    have atLimit := (run (searchBudget width)).1
    rw [atMax, ite_eq_left (show k < searchBudget width from bound)] at atLimit
    cases atLimit
    exact sz
  exact ⟨t,e,w,s,v,linked,profile,stops,seen,Nat.add_le_add late fuel,
    max_le_max searchSize space⟩

theorem empty_class :
    searchBudget 0 = 0 ∧ maxCells 0 = 0 ∧ verifier 0 = (0,0) := by
  have no : decode 0 = none := by decide
  have h : searchBudget 0 ≤ 0 := by
    apply (search_iff _ _).mpr
    intro Γ a fit
    have h : encode Γ a = 0 := by simpa using fit
    have d := (TypedSKGoalCodec.decode_exact _ _ _).mpr (rfl : encode Γ a = encode Γ a)
    rw [h,no] at d
    cases d
  have es : records 0 = [] := by
    simp [records, row, no]
  exact ⟨Nat.eq_zero_of_le_zero h, by rw [maxCells,es]; rfl, by rw [verifier,es]; rfl⟩

#print axioms verifier_profile
#print axioms positive_budget
#print axioms empty_class
end Roadmap45.Discovery.Batch
