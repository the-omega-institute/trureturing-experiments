import FirstRule
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4FirstMark

open TypedSK (Ty)
open TypedSKProofSearch (Rule)
open P4WorldIndices (numberedRule mask mask_fits world)
open private numericUpdate from BitmapRoundCode
open private firstFrom from FirstMark
open private report_iff_final from FirstMarkSemantics
open private readMark formulaIndex formulaIndex_reads introFlag elimFlag from WorldIndices

private def discoveredEarlier (u : List Ty) (round w : Nat) (t : Ty) : Prop :=
  w < 2^u.length ∧ t ∈ u ∧
  ∃ before < round, ∃ old,
    firstFrom u (w*u.length + u.idxOf t) round 0 0 =
      Nat.pair (before+1) old ∧
    old = (((numericUpdate u)^[before]) 0)

private theorem read_exposes (u : List Ty) (round w : Nat) (t : Ty)
    (distinct : u.Nodup) (bounded : w < 2^u.length)
    (reads : readMark u (((numericUpdate u)^[round]) 0) w t = true) :
    discoveredEarlier u round w t := by
  have member : t ∈ u := by
    by_contra missing
    simp [readMark, formulaIndex, missing] at reads
  have live : (((numericUpdate u)^[round]) 0).testBit (w*u.length+u.idxOf t) = true := by
    simpa [readMark, formulaIndex, member] using reads
  have someFirst := (report_iff_final u distinct _ round 0 0 (Nat.zero_testBit _)).mpr live
  obtain ⟨before, lt, report, _⟩ := first_snapshot u _ round 0 0 someFirst
  exact ⟨bounded, member, before, lt, _, by simpa only [Nat.zero_add] using report, rfl⟩

/-- Each immediate premise of a successful numerical rule has a strictly
earlier first round, using the original world coordinates. -/
theorem rule_premises (u : List Ty) (round w : Nat) (target : Ty) (rule : Rule)
    (distinct : u.Nodup) (bounded : w < 2^u.length)
    (chosen : numberedRule u (((numericUpdate u)^[round]) 0) w target = some rule) :
    match rule with
    | .hyp => target ∈ world u w
    | .intro => ∃ a b, target = .arr a b ∧
        discoveredEarlier u round (mask u (a :: world u w)) b
    | .elim a => discoveredEarlier u round w (.arr a target) ∧ discoveredEarlier u round w a := by
  let old := ((numericUpdate u)^[round]) 0
  change numberedRule u old w target = some rule at chosen
  unfold numberedRule at chosen
  split at chosen
  · rename_i mem
    obtain rfl := Option.some.inj chosen.symm
    exact mem
  · split at chosen
    · rename_i active
      obtain rfl := Option.some.inj chosen.symm
      cases target with
      | atom n => simp [introFlag] at active
      | arr a b =>
        refine ⟨a, b, rfl, ?_⟩
        exact read_exposes u round _ b distinct (mask_fits _ _) active
    · cases found : u.find? (elimFlag u old w target) with
      | none => simp [found] at chosen
      | some a =>
        rw [found, Option.map_some] at chosen
        obtain rfl := Option.some.inj chosen.symm
        have flags : elimFlag u old w target a = true := List.find?_some found
        have both := Bool.and_eq_true_iff.mp flags
        exact ⟨read_exposes u round w (.arr a target) distinct bounded both.1,
          read_exposes u round w a distinct bounded both.2⟩

#print axioms rule_premises
end D5.S0.Rewriting.P4FirstMark
