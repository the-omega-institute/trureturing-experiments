import BatchVerificationV5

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
open private fixedProgram from D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance
open private row from BatchVerificationV5
open private physical from PositiveMachineV3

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
      fullRun fixedProgram (pack r) (firstBudget r - 1) v ∧
      observation v = some (.ok ()) ∧
      w + 1 + firstBudget r ≤ timeLimit width ∧
      max s.size v.size ≤ cellLimit width := by
  obtain ⟨t,e,wire,w,s,v,profile,read,decoded,loaded,linked,early,atFirst,_,_,_,seen⟩ :=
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
  have returned : run table (firstBudget r) (initialConfig fixedProgram (pack r)) =
      some (.inr (true,v)) := atFirst
  obtain ⟨written,check,_⟩ := physical fixedProgram (pack r) _ _ returned
  have exactFirst : firstBudget r = written+1 := by
    have h := (check (firstBudget r)).1
    rw [returned] at h
    by_cases less : written < firstBudget r
    · have more : ¬ written+1 < firstBudget r := by
        intro hi
        have short := early (written+1) hi
        have runOk := (check (written+1)).1
        rw [ite_eq_left (Nat.lt_succ_self _)] at runOk
        change run table (written+1) (initialConfig fixedProgram (pack r)) = none at short
        rw [short] at runOk
        cases runOk
      omega
    · rw [ite_eq_right less] at h
      cases h
  have stops : fullRun fixedProgram (pack r) (firstBudget r - 1) v := by
    rw [exactFirst, Nat.add_sub_cancel]
    exact check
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

#print axioms positive_budget
#print axioms empty_class
end Roadmap45.Discovery.Batch
