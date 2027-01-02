import BatchSearch

set_option autoImplicit false
namespace Roadmap45.Discovery.Batch

open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSK (Ty Term)
open TypedSKProofAcceptance (Evidence)
open TypedSKGoalCodec (encode decode)
open TypedSKSixStateAcceptance (Request table initial observation pack unpack)
open TypedSKSixStateEquivalence (firstBudget first_budget_spec)
open TypedSKProofWireBounds (request measures maximum)
open BiTagSixStateUniversal (initialConfig readValue)
open private resultSize measured_from_run maximum_iff from D5.S3.Quantum.Algebra.AffineWalsh.TypedSKProofWireBounds

private def measure (fuel : Nat) (Γ : List Ty) (a : Ty) : Nat × Nat × Nat :=
  match run table fuel (initialConfig positive (encode Γ a)) with
  | some (.inr (true, s)) =>
    match (originalRead Γ a s).bind unpack with
    | some r => (s.size, measures r)
    | none => (s.size,0,0)
  | _ => (0,0,0)

private def row (width raw : Nat) : Option (Nat × Nat × Nat) :=
  (decode raw).map fun pair => measure (searchBudget width) pair.1 pair.2

def records (width : Nat) : List (Nat × Nat × Nat) :=
  (List.range (2^width)).filterMap (row width)

def maxCells (width : Nat) : Nat :=
  ((records width).map Prod.fst).foldr max 0

def verifier (width : Nat) : Nat × Nat :=
  maximum ((records width).map Prod.snd)

private theorem max_iff (xs : List Nat) (size : Nat) :
    xs.foldr max 0 ≤ size ↔ ∀ n ∈ xs, n ≤ size := by
  induction xs with
  | nil => simp
  | cons x xs ih => simp [ih]

theorem limits_iff (width S F V : Nat) :
    maxCells width ≤ S ∧ (verifier width).1 ≤ F ∧ (verifier width).2 ≤ V ↔
      ∀ Γ a, encode Γ a < 2^width →
        let value := measure (searchBudget width) Γ a
        value.1 ≤ S ∧ value.2.1 ≤ F ∧ value.2.2 ≤ V := by
  rw [maxCells, verifier, max_iff, maximum_iff]
  constructor
  · intro h Γ a fit
    let value := measure (searchBudget width) Γ a
    have included : value ∈ records width := by
      apply List.mem_filterMap.mpr
      refine ⟨encode Γ a, List.mem_range.mpr fit, ?_⟩
      rw [row, (TypedSKGoalCodec.decode_exact _ _ _).mpr rfl]
      rfl
    exact ⟨h.1 value.1 (List.mem_map_of_mem included),
      h.2 value.2 (List.mem_map_of_mem included)⟩
  · intro all
    have bounded (v : Nat × Nat × Nat) (h : v ∈ records width) :
        v.1 ≤ S ∧ v.2.1 ≤ F ∧ v.2.2 ≤ V := by
      obtain ⟨raw,inside,ok⟩ := List.mem_filterMap.mp h
      obtain ⟨⟨Γ,a⟩,given,rfl⟩ := Option.map_eq_some_iff.mp ok
      have eq := (TypedSKGoalCodec.decode_exact _ _ _).mp given
      subst raw
      exact all Γ a (List.mem_range.mp inside)
    constructor
    · intro n h
      obtain ⟨v,mem,rfl⟩ := List.mem_map.mp h
      exact (bounded _ mem).1
    · intro p h
      obtain ⟨v,mem,rfl⟩ := List.mem_map.mp h
      exact (bounded _ mem).2

theorem search_bound (width : Nat) (Γ : List Ty) (a : Ty) (fit : encode Γ a < 2^width) :
    ∃ w s, fullRun positive (encode Γ a) w s ∧ w+1 ≤ searchBudget width ∧
      s.size ≤ maxCells width := by
  obtain ⟨w,s,profile,enough,h⟩ := at_bound width Γ a fit
  have lim := (limits_iff width _ _ _).mp
    ⟨Nat.le_refl _,Nat.le_refl _,Nat.le_refl _⟩ Γ a fit
  unfold measure at lim
  rw [h] at lim
  have lim := lim.1
  change (match (originalRead Γ a s).bind unpack with
    | some r => (s.size, measures r)
    | none => (s.size,0,0)).1 ≤ maxCells width at lim
  exact ⟨w,s,profile,enough,by cases h : (originalRead Γ a s).bind unpack <;> rw [h] at lim <;> exact lim⟩

theorem verification_bound (width : Nat) (Γ : List Ty) (a : Ty)
    (fit : encode Γ a < 2^width) (s : Tape) (r : Request)
    (returned : run table (searchBudget width) (initialConfig positive (encode Γ a)) =
      some (.inr (true,s))) (linked : (originalRead Γ a s).bind unpack = some r) :
    ∃ v, run table (firstBudget r) (initial r) = some (.inr (true,v)) ∧
      firstBudget r ≤ (verifier width).1 ∧ v.size ≤ (verifier width).2 ∧
      observation v = some (TypedSKExecutableAcceptance.accept r.context r.subject r.declared r.evidence) := by
  have lim := (limits_iff width _ _ _).mp
    ⟨Nat.le_refl _,Nat.le_refl _,Nat.le_refl _⟩ Γ a fit
  unfold measure at lim
  rw [returned] at lim
  change let value := match (originalRead Γ a s).bind unpack with
    | some r => (s.size,measures r)
    | none => (s.size,0,0)
    ; value.1 ≤ maxCells width ∧ value.2.1 ≤ (verifier width).1 ∧ value.2.2 ≤ (verifier width).2 at lim
  rw [linked] at lim
  obtain ⟨_,v,halt,_,seen⟩ := first_budget_spec r
  have read : (measures r).2 = v.size := measured_from_run r v halt
  exact ⟨v,halt,lim.2.1,read ▸ lim.2.2,seen⟩

#print axioms limits_iff
#print axioms search_bound
#print axioms verification_bound
end Roadmap45.Discovery.Batch
