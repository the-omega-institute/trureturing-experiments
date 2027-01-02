import ReplayBridge
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace Roadmap45.IdentityCertificate

open D5.S0.Computability
open Complexity (Machine Config Symbol)
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open private batch_eq advance_run advances_add batch from BinaryReplay

def frame {m : Machine} (c : Config m) : Nat × List Symbol × List Symbol :=
  (c.state.val, c.tape.left, c.tape.right)

def continueFrame (m : Machine) (blocks : List Nat) (start : Config m) :
    Option (Nat × List Symbol × List Symbol) :=
  match batch m blocks (.inr start) with
  | .inl _ => none
  | .inr c => some (frame c)

private theorem frame_exact {m : Machine} (c d : Config m) (eq : frame c = frame d) : c = d := by
  rcases c with ⟨q,⟨l,r⟩⟩
  rcases d with ⟨p,⟨a,b⟩⟩
  simp only [frame, Prod.mk.injEq] at eq
  obtain ⟨state,left,right⟩ := eq
  cases Fin.ext state
  cases left
  cases right
  rfl

theorem resume_frame (m : Machine) (blocks : List Nat) (start stop : Config m)
    (same : continueFrame m blocks start = some (frame stop)) (fuel : Nat) :
    Complexity.run m ((blocks.map (fun i => 2^i)).sum + fuel) start =
      Complexity.run m fuel stop := by
  unfold continueFrame at same
  cases h : batch m blocks (.inr start) with
  | inl _ => simp only [h, reduceCtorEq] at same
  | inr c =>
    have equal := frame_exact c stop (by simpa only [h, Option.some.injEq] using same)
    rw [← advance_run, advances_add, ← batch_eq, h, equal, advance_run]

theorem gathered_resume (m : Machine) (pages : Array Nat)
    (checked : Checked (rowOK m pages) 0 (m.states+1)) (blocks : List Nat)
    (start stop : Config m)
    (same : continueFrame (gathered m pages) blocks ⟨start.state,start.tape⟩ = some (frame stop))
    (fuel : Nat) :
    Complexity.run m ((blocks.map (fun i => 2^i)).sum + fuel) start =
      Complexity.run m fuel stop := by
  have h := resume_frame (gathered m pages) blocks ⟨start.state,start.tape⟩ ⟨stop.state,stop.tape⟩ same fuel
  rwa [gathered_run m pages checked, gathered_run m pages checked] at h

#print axioms gathered_resume

end Roadmap45.IdentityCertificate
