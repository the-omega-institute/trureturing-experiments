import ResourceEnvelopeV2

set_option autoImplicit false
namespace Roadmap45.Discovery.Batch

open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSK (Ty Term)
open TypedSKGoalCodec (encode decode)
open TypedSKSixStateAcceptance (Request table initial observation pack unpack)
open TypedSKSixStateEquivalence (firstBudget first_budget_spec)
open BiTagSixStateUniversal (initialConfig readValue)
open private measure max_iff row from BatchVerificationV5

private def ready (raw fuel : Nat) : Bool :=
  ResourceBounds.halted (run table fuel (initialConfig positive raw))

private theorem eventually (Γ : List Ty) (a : Ty) : ∃ n, ready (encode Γ a) n = true := by
  obtain ⟨_,w,s,profile,_⟩ := total_search Γ a
  have h := (profile (w+1)).1
  rw [ite_eq_left (Nat.lt_succ_self _)] at h
  exact ⟨w+1,by rw [ready,h]; rfl⟩

def first (Γ : List Ty) (a : Ty) : Nat := Nat.find (eventually Γ a)

theorem first_exact (Γ : List Ty) (a : Ty) (w : Nat) (s : Tape)
    (profile : fullRun positive (encode Γ a) w s) :
    first Γ a = w+1 := by
  have hi : first Γ a ≤ w+1 := by
    apply Nat.find_min' (eventually Γ a)
    rw [ready, (profile (w+1)).1, ite_eq_left (Nat.lt_succ_self _)]
    rfl
  have lo : w < first Γ a := by
    have h : ready (encode Γ a) (first Γ a) = true := Nat.find_spec (eventually Γ a)
    rw [ready, (profile _).1] at h
    split at h
    · assumption
    · cases h
  exact Nat.le_antisymm hi lo

private def output (c : Config) (fuel : Nat) : Option Tape :=
  match run table fuel c with
  | some (.inr (true,s)) => some s
  | _ => none

private def chargeAt (Γ : List Ty) (a : Ty) (fuel : Nat) : Nat :=
  let s := output (initialConfig positive (encode Γ a)) fuel
  let r := s.bind (fun t => (originalRead Γ a t).bind unpack)
  fuel + (r.map firstBudget).getD 0

def charge (Γ : List Ty) (a : Ty) : Nat := chargeAt Γ a (first Γ a)

def together (width : Nat) : Nat :=
  ((List.range (2^width)).filterMap (fun raw =>
    (decode raw).map fun pair => charge pair.1 pair.2)).foldr max 0

theorem together_iff (width budget : Nat) :
    together width ≤ budget ↔
      ∀ Γ a, encode Γ a < 2 ^ width → charge Γ a ≤ budget := by
  rw [together, max_iff]
  constructor
  · intro all Γ a fit
    apply all
    apply List.mem_filterMap.mpr
    refine ⟨encode Γ a,List.mem_range.mpr fit,?_⟩
    rw [(TypedSKGoalCodec.decode_exact _ _ _).mpr rfl]
    rfl
  · intro all x hx
    obtain ⟨raw,fit,read⟩ := List.mem_filterMap.mp hx
    obtain ⟨⟨Γ,a⟩,decoded,rfl⟩ := Option.map_eq_some_iff.mp read
    have same := (TypedSKGoalCodec.decode_exact _ _ _).mp decoded
    subst raw
    exact all Γ a (List.mem_range.mp fit)

theorem charge_exact (Γ : List Ty) (a : Ty) (w : Nat) (s : Tape)
    (profile : fullRun positive (encode Γ a) w s) :
    charge Γ a = w+1 +
      (((originalRead Γ a s).bind unpack).map firstBudget).getD 0 := by
  have h := (profile (w+1)).1
  rw [ite_eq_left (Nat.lt_succ_self _)] at h
  rw [charge, first_exact Γ a w s profile]
  have tape : output (initialConfig positive (encode Γ a)) (w+1) = some s := by
    rw [output, h]
  simp only [chargeAt, tape, Option.bind_some]

private theorem chosen_bound (x : Option Request) (m : Nat)
    (le : ∀ r, x = some r → firstBudget r ≤ m) :
    (x.map firstBudget).getD 0 ≤ m := by
  cases x with
  | none => rw [Option.map_none, Option.getD_none]; exact Nat.zero_le _
  | some r => rw [Option.map_some, Option.getD_some]; exact le r rfl

theorem separate_bound (width : Nat) : together width ≤ timeLimit width := by
  apply (together_iff width (timeLimit width)).mpr
  intro Γ a fit
  obtain ⟨w,s,profile,early,halt⟩ := at_bound width Γ a fit
  rw [charge_exact Γ a w s profile]
  change w+1 + _ ≤ searchBudget width + (verifier width).1
  have verify : ∀ r, (originalRead Γ a s).bind unpack = some r → firstBudget r ≤ (verifier width).1 := by
    intro r hit
    exact (verification_bound width Γ a fit s r halt hit).choose_spec.2.1
  exact Nat.add_le_add early (chosen_bound _ _ verify)

theorem exact_pos (width : Nat) (Γ : List Ty) (a : Ty) (fit : encode Γ a < 2^width)
    (ok : TypedSKProofSearch.search Γ a = true) :
    ∃ t e w s, fullRun positive (encode Γ a) w s ∧
      (originalRead Γ a s).bind unpack = some (TypedSKProofWireBounds.request Γ a (t,e)) ∧
      w+1 + firstBudget (TypedSKProofWireBounds.request Γ a (t,e)) ≤ together width := by
  obtain ⟨t,e,_,w,s,_,profile,_,_,_,linked,_⟩ := delivery Γ a ok
  have h := (together_iff width (together width)).mp (Nat.le_refl _) Γ a fit
  rw [charge_exact Γ a w s profile, linked] at h
  rw [Option.map_some, Option.getD_some] at h
  exact ⟨t,e,w,s,profile,linked,h⟩

#print axioms together_iff
#print axioms charge_exact
#print axioms separate_bound
#print axioms exact_pos
end Roadmap45.Discovery.Batch
