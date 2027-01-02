import ExactBatchV5

set_option autoImplicit false
namespace Roadmap45.Discovery.Batch

open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSK (Ty Term)
open TypedSKProofAcceptance (Evidence)
open TypedSKGoalCodec (encode)
open TypedSKSixStateAcceptance (table initial observation pack unpack)
open TypedSKSixStateEquivalence (firstBudget)
open BiTagSixStateUniversal (initialConfig readValue)
open private measure from BatchVerificationV5

private def space (width : Nat) (Γ : List Ty) (a : Ty) : Nat :=
  let m := measure (searchBudget width) Γ a
  max m.1 m.2.2

/-- This is the exact worst peak when the two machines reuse one tape.
Accounting for two simultaneously retained tapes is a different cost model. -/
theorem space_iff (width budget : Nat) :
    cellLimit width ≤ budget ↔
      ∀ Γ a, encode Γ a < 2^width → space width Γ a ≤ budget := by
  rw [cellLimit, max_le_iff]
  constructor
  · intro h Γ a fit
    have lim := (limits_iff width budget (verifier width).1 budget).mp
      ⟨h.1,Nat.le_refl _,h.2⟩ Γ a fit
    exact max_le lim.1 lim.2.2
  · intro h
    have lim := (limits_iff width (maxCells width) (verifier width).1 (verifier width).2).mp
      ⟨Nat.le_refl _,Nat.le_refl _,Nat.le_refl _⟩
    have cover : maxCells width ≤ budget ∧ (verifier width).1 ≤ (verifier width).1 ∧
        (verifier width).2 ≤ budget := by
      apply (limits_iff width budget _ _).mpr
      intro Γ a fit
      have bound := (max_le_iff.mp (h Γ a fit))
      exact ⟨bound.1,(lim Γ a fit).2.1,bound.2⟩
    exact ⟨cover.1,cover.2.2⟩

theorem joint_bounds (width : Nat) (Γ : List Ty) (a : Ty) (fit : encode Γ a < 2^width)
    (yes : TypedSKProofSearch.search Γ a = true) :
    ∃ (t : Term) (e : Evidence) (w : Nat) (s v : Tape),
      let r := TypedSKProofWireBounds.request Γ a (t,e)
      fullRun positive (encode Γ a) w s ∧
      (originalRead Γ a s).bind unpack = some r ∧
      run table (firstBudget r) (initial r) = some (.inr (true,v)) ∧
      observation v = some (.ok ()) ∧
      w+1 + firstBudget r ≤ together width ∧
      max s.size v.size ≤ cellLimit width := by
  obtain ⟨t,e,_,w,s,v,profile,_,_,_,linked,_,first,_,_,_,seen⟩ := delivery Γ a yes
  let r := TypedSKProofWireBounds.request Γ a (t,e)
  have time := (together_iff width (together width)).mp (Nat.le_refl _) Γ a fit
  rw [charge_exact Γ a w s profile, linked, Option.map_some, Option.getD_some] at time
  have h := (search_iff width (searchBudget width)).mp (Nat.le_refl _) Γ a fit
  have enough := (profile (searchBudget width)).1
  rw [enough] at h
  by_cases done : w < searchBudget width
  · rw [ite_eq_left done] at enough
    obtain ⟨other,verified,_,cells,_⟩ := verification_bound width Γ a fit s r enough linked
    have same : other = v := by rw [first] at verified; cases verified; rfl
    subst other
    obtain ⟨k,out,run,low,peak⟩ := search_bound width Γ a fit
    have result := (run (searchBudget width)).1
    rw [ite_eq_left (show k < searchBudget width from low), enough] at result
    cases result
    exact ⟨t,e,w,s,v,profile,linked,first,seen,time,max_le_max peak cells⟩
  · rw [ite_eq_right done] at h
    cases h

#print axioms space_iff
#print axioms joint_bounds
end Roadmap45.Discovery.Batch
