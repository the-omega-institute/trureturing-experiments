import SearchTotal

set_option autoImplicit false
namespace Roadmap45.Discovery.Batch

open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSK (Ty Term)
open TypedSKGoalCodec (encode decode)
open TypedSKSixStateAcceptance (table)
open BiTagSixStateUniversal (initialConfig readValue)
open ResourceBounds (halted)
open private commonFuel common_fuel_iff from D5.S0.Computability.WordNetwork.ResourceBounds

def starts (width : Nat) : List Config :=
  (List.range (2^width)).filterMap fun raw =>
    (decode raw).map (fun _ => initialConfig positive raw)

private theorem start_iff (width : Nat) (c : Config) :
    c ∈ starts width ↔ ∃ Γ a, encode Γ a < 2^width ∧ c = initialConfig positive (encode Γ a) := by
  rw [starts, List.mem_filterMap]
  constructor
  · rintro ⟨raw, inside, present⟩
    obtain ⟨⟨Γ,a⟩, decoded, rfl⟩ := Option.map_eq_some_iff.mp present
    have eq := (TypedSKGoalCodec.decode_exact _ _ _).mp decoded
    subst raw
    exact ⟨Γ,a,List.mem_range.mp inside,rfl⟩
  · rintro ⟨Γ,a,inside,rfl⟩
    exact ⟨encode Γ a, List.mem_range.mpr inside, by rw [(TypedSKGoalCodec.decode_exact _ _ _).mpr rfl]; rfl⟩

private theorem total (width : Nat) :
    ∀ c ∈ starts width, ∃ fuel answer out, run table fuel c = some (.inr (answer,out)) := by
  intro c hc
  obtain ⟨Γ,a,_,rfl⟩ := (start_iff width c).mp hc
  obtain ⟨_,writes,out,profile,_⟩ := total_search Γ a
  have enough := (profile (writes+1)).1
  rw [ite_eq_left (Nat.lt_succ_self _)] at enough
  exact ⟨_,_,_,enough⟩

/-- Enumerate the actual legal input codes and run the bounded table until
every one halts. No undecidable predicate is used as a filter. -/
def searchBudget (width : Nat) := commonFuel table (starts width) (total width)

theorem search_iff (width fuel : Nat) :
    searchBudget width ≤ fuel ↔
      ∀ Γ a, encode Γ a < 2^width →
        halted (run table fuel (initialConfig positive (encode Γ a))) = true := by
  rw [searchBudget, common_fuel_iff]
  constructor
  · intro all Γ a inside
    exact all _ ((start_iff _ _).mpr ⟨Γ,a,inside,rfl⟩)
  · intro all c hc
    obtain ⟨Γ,a,inside,rfl⟩ := (start_iff width c).mp hc
    exact all Γ a inside

theorem at_bound (width : Nat) (Γ : List Ty) (a : Ty) (fit : encode Γ a < 2^width) :
    ∃ w out, fullRun positive (encode Γ a) w out ∧ w + 1 ≤ searchBudget width ∧
      run table (searchBudget width) (initialConfig positive (encode Γ a)) = some (.inr (true,out)) := by
  obtain ⟨_,w,out,always,_⟩ := total_search Γ a
  have done := (search_iff width (searchBudget width)).mp (Nat.le_refl _) Γ a fit
  have runAt := (always (searchBudget width)).1
  rw [runAt] at done
  by_cases later : w < searchBudget width
  · rw [ite_eq_left later] at runAt
    exact ⟨w,out,always,later,runAt⟩
  · rw [ite_eq_right later] at done
    cases done

#print axioms search_iff
#print axioms at_bound
end Roadmap45.Discovery.Batch
