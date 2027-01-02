import PackedStep
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace Roadmap45.PackedReplay

open D5.S0.Computability
open Complexity (Machine Config Tape)
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (rowOK)
open private moved block batch batch_eq advance_run advances_add from BinaryReplay

def once (states : Nat) (pages : Array Nat) : Result → Option Result
  | .inl done => some (.inl done)
  | .inr c => step states pages c

private theorem once_sound (m : Machine) (pages : Array Nat)
    (checked : Checked (rowOK m pages) 0 (m.states+1))
    (pos : (Bool × Tape) ⊕ Config m) (out : Result)
    (seen : once (m.states+1) pages (packResult pos) = some out) :
    packResult (moved m pos) = out := by
  cases pos with
  | inl done => exact Option.some.inj seen
  | inr c => exact step_sound m pages checked c out seen

def stage (states : Nat) (pages : Array Nat) : Nat → Result → Option Result
  | 0, pos => once states pages pos
  | n+1, pos =>
    match stage states pages n pos with
    | some (.inl terminal) => some (.inl terminal)
    | some (.inr next) => stage states pages n (.inr next)
    | none => none

private theorem block_halted (m : Machine) (n : Nat) (out : Bool × Tape) :
    block m n (.inl out) = .inl out := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [block, ih]

private theorem stage_sound (m : Machine) (pages : Array Nat)
    (checked : Checked (rowOK m pages) 0 (m.states+1))
    (n : Nat) (pos : (Bool × Tape) ⊕ Config m) (out : Result)
    (seen : stage (m.states+1) pages n (packResult pos) = some out) :
    packResult (block m n pos) = out := by
  induction n generalizing pos out with
  | zero => exact once_sound m pages checked pos out seen
  | succ n ih =>
    unfold stage at seen
    rw [block]
    cases h : stage (m.states+1) pages n (packResult pos) with
    | none => simp only [h, reduceCtorEq] at seen
    | some mid =>
      have agrees := ih pos mid h
      cases mid with
      | inl v =>
        have done : some (.inl v) = some out := by simpa only [h] using seen
        cases real : block m n pos with
        | inr current => simp only [real, packResult, reduceCtorEq] at agrees
        | inl terminal =>
          rw [block_halted]
          exact (show packResult (.inl terminal : (Bool × Tape) ⊕ Config m) = .inl v from by simpa only [real] using agrees).trans (Option.some.inj done)
      | inr q =>
        have rest : stage (m.states+1) pages n (packResult (block m n pos)) = some out := by
          rw [agrees]
          simpa only [h] using seen
        exact ih _ _ rest

def stages (states : Nat) (pages : Array Nat) : List Nat → Result → Option Result
  | [], pos => some pos
  | b::bs, pos =>
    match stage states pages b pos with
    | none => none
    | some mid => stages states pages bs mid

private theorem stages_sound (m : Machine) (pages : Array Nat)
    (checked : Checked (rowOK m pages) 0 (m.states+1))
    (blocks : List Nat) (pos : (Bool × Tape) ⊕ Config m) (out : Result)
    (seen : stages (m.states+1) pages blocks (packResult pos) = some out) :
    packResult (batch m blocks pos) = out := by
  induction blocks generalizing pos with
  | nil => exact Option.some.inj seen
  | cons b bs ih =>
    unfold stages at seen
    cases h : stage (m.states+1) pages b (packResult pos) with
    | none => simp only [h, reduceCtorEq] at seen
    | some mid =>
      have agrees := stage_sound m pages checked b pos mid h
      have rest : stages (m.states+1) pages bs (packResult (block m b pos)) = some out := by
        rw [agrees]
        simpa only [h] using seen
      exact ih _ rest

private theorem config_found {m : Machine} {pos : (Bool × Tape) ⊕ Config m} {stop : Config m}
    (packed : packResult pos = .inr (packConfig stop)) : pos = .inr stop := by
  cases pos with
  | inl v => cases packed
  | inr c => exact congrArg Sum.inr (config_exact (Sum.inr.inj packed))

theorem seek (m : Machine) (pages : Array Nat)
    (checked : Checked (rowOK m pages) 0 (m.states+1))
    (blocks : List Nat) (start stop : Config m)
    (seen : stages (m.states+1) pages blocks (.inr (packConfig start)) =
      some (.inr (packConfig stop))) (fuel : Nat) :
    Complexity.run m ((blocks.map (fun i => 2^i)).sum + fuel) start =
      Complexity.run m fuel stop := by
  have atStop := config_found (stages_sound m pages checked blocks (.inr start)
    (.inr (packConfig stop)) seen)
  rw [← advance_run, advances_add, ← batch_eq, atStop, advance_run]

#print axioms seek

end Roadmap45.PackedReplay
