import BatchSummary

set_option autoImplicit false
namespace Roadmap45.Discovery.Batch
open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSK (Ty)
open TypedSKGoalCodec (encode decode)
open TypedSKSixStateAcceptance (table unpack)
open BiTagSixStateUniversal (initialConfig readValue)
open private max_iff from BatchVerificationV5
open private output from ExactBatchV5

private def bitsAt (width raw : Nat) : Nat :=
  let tape := output (initialConfig positive raw) (searchBudget width)
  ((tape.bind readValue).getD 0).size

def outputWidth (width : Nat) : Nat :=
  ((List.range (2^width)).filterMap fun raw =>
    (decode raw).map (fun _ => bitsAt width raw)).foldr max 0

private theorem observed (width : Nat) (Γ : List Ty) (a : Ty) (fit : encode Γ a < 2^width) :
    ∃ w s wire, fullRun positive (encode Γ a) w s ∧ readValue s = some wire ∧
      bitsAt width (encode Γ a) = wire.size := by
  obtain ⟨wire,w,s,profile,read,_⟩ := total_search Γ a
  have done := (search_iff width (searchBudget width)).mp (Nat.le_refl _) Γ a fit
  have got := (profile (searchBudget width)).1
  rw [got] at done
  by_cases enough : w < searchBudget width
  · rw [ite_eq_left enough] at got
    refine ⟨w,s,wire,profile,read,?_⟩
    rw [bitsAt,output,got,Option.bind_some,read,Option.getD_some]
  · rw [ite_eq_right enough] at done
    cases done

/-- The least shared bit width for actual returned numbers. Absent positive
results read as zero. No negative certificate is counted in this class. -/
theorem output_width_iff (width limit : Nat) :
    outputWidth width ≤ limit ↔
      ∀ Γ a, encode Γ a < 2^width → ∀ fuel s wire,
        run table fuel (initialConfig positive (encode Γ a)) = some (.inr (true,s)) →
        readValue s = some wire → wire.size ≤ limit := by
  rw [outputWidth, max_iff]
  constructor
  · intro all Γ a fit fuel s wire halted read
    obtain ⟨w,out,actual,profile,seen,exactBits⟩ := observed width Γ a fit
    have same := (profile fuel).1
    rw [halted] at same
    split at same
    · cases same
      rw [read] at seen
      cases seen
      rw [← exactBits]
      apply all
      exact List.mem_filterMap.mpr ⟨encode Γ a,List.mem_range.mpr fit,
        by rw [(TypedSKGoalCodec.decode_exact _ _ _).mpr rfl]; rfl⟩
    · cases same
  · intro all n mem
    obtain ⟨raw,fit,h⟩ := List.mem_filterMap.mp mem
    obtain ⟨⟨Γ,a⟩,given,rfl⟩ := Option.map_eq_some_iff.mp h
    have same := (TypedSKGoalCodec.decode_exact _ _ _).mp given
    subst raw
    obtain ⟨w,out,wire,profile,read,bits⟩ := observed width Γ a (List.mem_range.mp fit)
    have done := (profile (w+1)).1
    rw [ite_eq_left (Nat.lt_succ_self _)] at done
    rw [bits]
    exact all Γ a (List.mem_range.mp fit) _ _ _ done read

theorem absent_cost (width : Nat) (Γ : List Ty) (a : Ty) (fit : encode Γ a < 2^width)
    (absent : TypedSKProofSearch.search Γ a = false) :
    ∃ w s, fullRun positive (encode Γ a) w s ∧ readValue s = some 0 ∧
      originalRead Γ a s = none ∧ charge Γ a = w+1 ∧
      w+1 ≤ together width ∧ s.size ≤ cellLimit width := by
  obtain ⟨wire,w,s,profile,read,missing,_⟩ := total_search Γ a
  rw [missing.mpr absent] at read
  have nz : encode Γ a ≠ 0 := by
    intro eq
    have d := (TypedSKGoalCodec.decode_exact _ _ _).mpr (rfl : encode Γ a = encode Γ a)
    rw [eq, show decode 0 = none by decide] at d
    cases d
  have no : originalRead Γ a s = none := by
    rw [originalRead,read,Option.bind_some,(TypedSKGoalCodec.decode_exact _ _ _).mpr rfl]
    simp [TypedSKProofWire.decode, Ne.symm nz]
  have exactCost : charge Γ a = w+1 := by
    rw [charge_exact Γ a w s profile, no]
    rfl
  have time := (together_iff width _).mp (Nat.le_refl _) Γ a fit
  rw [exactCost] at time
  obtain ⟨k,out,run,lower,peak⟩ := search_bound width Γ a fit
  have got := (run (searchBudget width)).1
  rw [ite_eq_left (show k < searchBudget width from lower)] at got
  have endTape := (profile (searchBudget width)).1
  rw [got] at endTape
  split at endTape
  · cases endTape
    exact ⟨w,s,profile,read,no,exactCost,time,peak.trans (Nat.le_max_left _ _)⟩
  · cases endTape

#print axioms output_width_iff
#print axioms absent_cost
end Roadmap45.Discovery.Batch
