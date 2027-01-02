import PackedPhysical

set_option autoImplicit false

namespace Roadmap45.PackedReplay

open D5.S0.Computability
open Complexity (Machine Config Tape)
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (rowOK)
open private advance advances_add advance_run terminal batch_eq from BinaryReplay
open private stages_sound from PackedFuel

def CheckedPath (m : Machine) (count : Nat) (first last : Result) : Prop :=
  ∀ position : (Bool × Tape) ⊕ Config m, packResult position = first →
    packResult (advance m count position) = last

theorem CheckedPath.join {m : Machine} {n k : Nat} {a b c : Result}
    (first : CheckedPath m n a b) (second : CheckedPath m k b c) :
    CheckedPath m (n+k) a c := by
  intro position atStart
  rw [advances_add]
  exact second _ (first _ atStart)

theorem checkedStages (m : Machine) (pages : Array Nat)
    (checked : Checked (rowOK m pages) 0 (m.states+1))
    (blocks : List Nat) (first last : Result)
    (seen : stages (m.states+1) pages blocks first = some last) :
    CheckedPath m ((blocks.map (fun i => 2^i)).sum) first last := by
  intro position atStart
  rw [← batch_eq]
  apply stages_sound m pages checked blocks
  rw [atStart]
  exact seen

theorem CheckedPath.continues {m : Machine} {n : Nat} {start : Config m} {last : Position}
    (path : CheckedPath m n (.inr (packConfig start)) (.inr last)) :
    Complexity.run m n start = none := by
  rw [← advance_run]
  have packed := path (.inr start) rfl
  cases h : advance m n (.inr start) with
  | inl done => simp only [h, packResult, reduceCtorEq] at packed
  | inr current => rfl

theorem CheckedPath.halts {m : Machine} {n : Nat} {start : Config m} {b : Bool} {t : Tape}
    (path : CheckedPath m n (.inr (packConfig start)) (.inl (b, packTape t))) :
    Complexity.run m n start = some (b, t) := by
  rw [← advance_run]
  have packed := path (.inr start) rfl
  cases h : advance m n (.inr start) with
  | inr current => simp only [h, packResult, reduceCtorEq] at packed
  | inl done =>
    obtain ⟨decision, tape⟩ := done
    have agreement : (decision, packTape tape) = (b, packTape t) := by
      rw [h] at packed
      exact Sum.inl.inj packed
    have sameDecision : decision = b := congrArg Prod.fst agreement
    have sameTape := tape_exact (congrArg Prod.snd agreement)
    change some (decision, tape) = some (b, t)
    rw [sameDecision, sameTape]

#print axioms checkedStages
#print axioms CheckedPath.halts

end Roadmap45.PackedReplay
