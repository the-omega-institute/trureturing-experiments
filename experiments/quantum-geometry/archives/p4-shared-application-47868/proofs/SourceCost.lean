import FixedCost

set_option autoImplicit false
namespace Roadmap45.SharedApplicationP1
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget normalizingTarget)
open TapeBoundaryAccounting (tally tally_account)
open private checker_halt normal_halt from SourceReceipt

/-- One source machine, including the terminal read, starting from its own loader. -/
def sourceStage {states : Nat} (p : Program states) (start last : Config)
    (scans writes cells peak : Nat) : Prop :=
  start.tape.size = cells ∧ last.tape.size = peak ∧ scans = writes + 1 ∧
  Advances p writes start last ∧ tick p last = .halt true last.tape ∧
  (∀ k, run p k start =
    if scans ≤ k then some (.inr (true, last.tape)) else none) ∧
  (∀ k mid, Advances p k start mid → k ≤ writes ∧ mid.tape.size ≤ peak) ∧
  ∃ e, tally p writes start = some (last,e) ∧ cells + e.leftEdges + e.implicitWrites = peak

private theorem finishRead {states : Nat} {p : Program states} {n : Nat}
    {start last : Config} (path : Advances p n start last)
    (halt : tick p last = .halt true last.tape) :
    run p (n+1) start = some (.inr (true, last.tape)) := by
  induction path with
  | zero => rw [run,halt]
  | more step _ ih => simpa only [run,step] using ih halt

private theorem account {states : Nat} {p : Program states} {n : Nat}
    {start last : Config} (path : Advances p n start last)
    (halt : tick p last = .halt true last.tape) (valid : start.Valid states) :
    sourceStage p start last (n+1) n start.tape.size last.tape.size := by
  obtain ⟨writes,_,_,_,profile,_,peak⟩ :=
    ResourceBounds.halt_cost p (n+1) start valid true last.tape (finishRead path halt)
  have upper : writes < n+1 := by
    have h := profile (n+1)
    rw [finishRead path halt] at h
    split at h
    · assumption
    · cases h
  have exactCount : writes = n := by
    have lower := (peak n last path).1
    omega
  subst writes
  obtain ⟨e,eq,added,_⟩ := (tally_account p start n last).mp path
  refine ⟨rfl,rfl,rfl,path,halt,?_,peak,e,eq,added.symm⟩
  intro k
  exact profile k

theorem source_cost :
    sourceStage checkingTarget.program (checkingTarget.initial input) checkerEnd
      133425 133424 50 111 ∧
    sourceStage normalizingTarget.program (normalizingTarget.initial input) normalEnd
      103493 103492 57 62 ∧
    witness.checkingFuel + witness.evaluationFuel = 236918 ∧
    133424 + 103492 = 236916 ∧ max (checkerEnd.tape.size) (normalEnd.tape.size) = 111 := by
  have checkValid : (checkingTarget.initial input).Valid 4008 :=
    (initial_valid checkingTarget.program input).1
  have normValid : (normalizingTarget.initial input).Valid 3596 := by
    constructor
    · decide +kernel
    · have validCells (xs : List Complexity.Symbol) :
          ∀ w ∈ xs.map encodeCell, w.val < 4 := by
        intro w hw
        obtain ⟨s,_,rfl⟩ := List.mem_map.mp hw
        exact (symbolCode s).isLt
      exact ⟨validCells _,validCells _⟩
  exact ⟨account actual_checker_path checker_halt checkValid,
    account actual_normal_path normal_halt normValid,rfl,rfl,rfl⟩

#print axioms source_cost
end Roadmap45.SharedApplicationP1
