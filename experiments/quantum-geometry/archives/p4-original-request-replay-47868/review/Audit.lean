import BatchSummary

set_option autoImplicit false
namespace Roadmap45.Discovery.Batch
open D5.S0.Rewriting
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSK (Ty)
open TypedSKGoalCodec (encode decode)
open TypedSKSixStateAcceptance (unpack)
open TypedSKSixStateEquivalence (firstBudget)
open private space from BatchSummary

theorem independent_empty (width : Nat) (no : ∀ Γ a, ¬ encode Γ a < 2^width) :
    together width = 0 ∧ cellLimit width = 0 := by
  exact ⟨Nat.eq_zero_of_le_zero ((together_iff width 0).mpr
    (fun Γ a fit => (no Γ a fit).elim)), Nat.eq_zero_of_le_zero
    ((space_iff width 0).mpr (fun Γ a fit => (no Γ a fit).elim))⟩

theorem independent_zero_width : together 0 = 0 ∧ cellLimit 0 = 0 := by
  apply independent_empty
  intro Γ a fit
  have eq : encode Γ a = 0 := by simpa using fit
  have d := (TypedSKGoalCodec.decode_exact _ _ _).mpr (rfl : encode Γ a = encode Γ a)
  rw [eq, show decode 0 = none by decide] at d
  cases d

theorem independent_no_positive (width : Nat) (Γ : List Ty) (a : Ty)
    (fit : encode Γ a < 2^width) (absent : TypedSKProofSearch.search Γ a = false) :
    ∃ w s, fullRun positive (encode Γ a) w s ∧
      charge Γ a = w+1 ∧ space width Γ a = s.size := by
  obtain ⟨wire,w,s,profile,read,zero,_⟩ := total_search Γ a
  rw [zero.mpr absent] at read
  have nz : encode Γ a ≠ 0 := by
    intro eq
    have d := (TypedSKGoalCodec.decode_exact _ _ _).mpr (rfl : encode Γ a = encode Γ a)
    rw [eq, show decode 0 = none by decide] at d
    cases d
  have missing : originalRead Γ a s = none := by
    rw [originalRead,read,Option.bind_some,(TypedSKGoalCodec.decode_exact _ _ _).mpr rfl]
    simp [TypedSKProofWire.decode, Ne.symm nz]
  have enough := (search_iff width (searchBudget width)).mp (Nat.le_refl _) Γ a fit
  have got := (profile (searchBudget width)).1
  rw [got] at enough
  by_cases h : w < searchBudget width
  · rw [ite_eq_left h] at got
    refine ⟨w,s,profile,?_,?_⟩
    · rw [charge_exact Γ a w s profile, missing]; rfl
    · unfold space
      change let m : Nat × Nat × Nat := match
        (D5.S0.Computability.WordNetwork.run TypedSKSixStateAcceptance.table
          (searchBudget width) (BiTagSixStateUniversal.initialConfig positive (encode Γ a))) with
        | some (.inr (true, t)) => match (originalRead Γ a t).bind unpack with
          | some r => (t.size, TypedSKProofWireBounds.measures r)
          | none => (t.size,0,0)
        | _ => (0,0,0)
      ; max m.1 m.2.2 = s.size
      rw [got]
      change (let m : Nat × Nat × Nat :=
        match (originalRead Γ a s).bind unpack with
        | some r => (s.size, TypedSKProofWireBounds.measures r)
        | none => (s.size,0,0); max m.1 m.2.2) = s.size
      rw [missing]
      exact Nat.max_zero s.size
  · rw [ite_eq_right h] at enough
    cases enough

theorem independent_separated (width : Nat) (nonzero : 0 < timeLimit width) :
    together width < timeLimit width ↔
      ∀ Γ a, encode Γ a < 2^width → ∀ w s,
        fullRun positive (encode Γ a) w s →
        w+1 ≠ searchBudget width ∨
        (((originalRead Γ a s).bind unpack).map firstBudget).getD 0 ≠ (verifier width).1 := by
  constructor
  · intro strict Γ a fit w s profile
    have cost := (together_iff width _).mp (Nat.le_refl _) Γ a fit
    rw [charge_exact Γ a w s profile] at cost
    unfold timeLimit at strict
    omega
  · intro split
    have bound : together width ≤ timeLimit width - 1 := by
      apply (together_iff width _).mpr
      intro Γ a fit
      obtain ⟨w,s,profile,lo,halt⟩ := at_bound width Γ a fit
      have differs := split Γ a fit w s profile
      have hi : (((originalRead Γ a s).bind unpack).map firstBudget).getD 0 ≤ (verifier width).1 := by
        cases h : (originalRead Γ a s).bind unpack with
        | none => simp
        | some r =>
          rw [Option.map_some, Option.getD_some]
          exact (verification_bound width Γ a fit s r halt h).choose_spec.2.1
      rw [charge_exact Γ a w s profile]
      unfold timeLimit
      omega
    omega

#print axioms independent_empty
#print axioms independent_zero_width
#print axioms independent_no_positive
#print axioms independent_separated
end Roadmap45.Discovery.Batch
