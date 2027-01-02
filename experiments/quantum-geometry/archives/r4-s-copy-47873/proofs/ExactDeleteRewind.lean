import ExactDelete
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace Roadmap45.SCopyMovement

open Complexity
open Complexity.StackCompiler
open private resume from ExactDelete

private theorem sequence_exact (M N : Machine) (steps : Nat) (c : Config M)
    (out : Tape) (short : run M steps c = none)
    (stop : run M (steps+1) c = some (true,out))
    (nonempty : out.right ≠ []) (fuel : Nat) :
    run (sequenceMachine M N) ((steps+1)+fuel) ⟨sequenceLeft M N c.state,c.tape⟩ =
    run N fuel ⟨N.start,out⟩ := by
  rw [continue_exact M (sequenceMachine M N) (sequenceLeft M N) (sequenceRight M N N.start)
    (sequence_code_left M N) steps c out short stop nonempty]
  exact (run_rename N (sequenceMachine M N) (sequenceRight M N)
    (sequence_code_right M N) fuel ⟨N.start,out⟩)

private theorem rewind_boundary_short (left : List Symbol) (head : Symbol)
    (right back : List Symbol) (hh : head ≠ .blank) (hl : ∀ a ∈ left, a ≠ .blank) :
    run rewindMachine (left.length + 2) ⟨0, ⟨left ++ .blank :: back, head :: right⟩⟩ = none := by
  induction left generalizing head right with
  | nil =>
    have h : head ≠ .blank := hh
    rw [show ([ ] : List Symbol).length + 2 = 2 from rfl]
    cases head with
    | blank => exact (h rfl).elim
    | bit b => cases b <;> rfl
    | sep => rfl
  | cons a rest ih =>
    have ha : a ≠ .blank := hl a (by simp)
    have hr : ∀ b ∈ rest, b ≠ .blank := fun b hb => hl b (by simp [hb])
    have first : run rewindMachine ((rest.length+2)+1)
          ⟨0,⟨a::(rest ++ .blank::back),head::right⟩⟩ =
        run rewindMachine (rest.length+2)
          ⟨0,⟨rest ++ .blank::back,a::head::right⟩⟩ := by
      refine resume (m := rewindMachine) _ _ head .left 0 ?_
      simpa only [Tape.read, List.headD_cons, ite_eq_right hh] using
        rewind_code_scan head
    rw [show (a::rest).length+2 = (rest.length+2)+1 by simp,
      List.cons_append, first]
    exact ih a (head::right) ha hr

private theorem rewind_from_blank_short (beforeCells back right : List Symbol)
    (hp : beforeCells ≠ []) (hn : ∀ a ∈ beforeCells, a ≠ .blank) :
    run rewindFromBlankMachine (beforeCells.length + 3)
      ⟨rewindFromBlankMachine.start, ⟨beforeCells ++ .blank :: back, .blank :: right⟩⟩ =
      none := by
  cases beforeCells with
  | nil => exact (hp rfl).elim
  | cons a rest =>
    have ha := hn a (by simp)
    have hr : ∀ b ∈ rest, b ≠ .blank := fun b hb => hn b (by simp [hb])
    let start : Config moveLeftMachine :=
      ⟨moveLeftMachine.start,⟨a::(rest ++ .blank::back),.blank::right⟩⟩
    have stop := moveLeft_run .blank a (rest ++ .blank::back) right
    have early : run moveLeftMachine 1 start = none := by
      unfold start
      rw [run]
      have eq : moveLeftMachine.code moveLeftMachine.start .blank = .step .blank .left 1 := by decide
      rw [show (⟨a :: (rest ++ .blank :: back), .blank :: right⟩ : Tape).read = .blank from rfl, eq]
      rfl
    have h := sequence_exact moveLeftMachine rewindMachine 1 start _ early stop
      (List.cons_ne_nil _ _) (rest.length+2)
    have arith : (a::rest).length+3 = (1+1)+(rest.length+2) := by simp; omega
    rw [arith]
    exact h.trans (rewind_boundary_short rest a (.blank::right) back ha hr)

private theorem nonzero_padding (n : Nat) :
    List.replicate (max 2 (n+1)) Symbol.blank =
      .blank :: List.replicate ((max 2 (n+1))-1) .blank := by
  have nz : 1 ≤ max 2 (n+1) := by omega
  have eq := congrArg (fun k => List.replicate k Symbol.blank) (Nat.sub_add_cancel nz).symm
  exact eq.trans List.replicate_succ

/-- The padded deletion-and-rewind macro has its exact first stop time and
returns the complete home representation, including all old trailing blanks
that have not been consumed. -/
theorem delete_rewind_padded (removed : Symbol) (beforeCells suffix : List Symbol)
    (hp : beforeCells ≠ []) (hl : ∀ a ∈ beforeCells, a ≠ .blank)
    (hr : ∀ a ∈ suffix, a ≠ .blank) (n : Nat) :
    let input : Config deleteRewindMachine :=
      ⟨deleteRewindMachine.start,
        ⟨beforeCells ++ [.blank],removed::suffix ++ List.replicate n .blank⟩⟩
    let output : Tape :=
      ⟨[.blank],beforeCells.reverse ++ suffix ++ List.replicate (max 2 (n+1)) .blank⟩
    run deleteRewindMachine (beforeCells.length + 4*suffix.length + 7) input = none ∧
    run deleteRewindMachine (beforeCells.length + 4*suffix.length + 8) input =
      some (true,output) := by
  let part := suffix.reverse ++ beforeCells
  let trail := List.replicate ((max 2 (n+1))-1) Symbol.blank
  let start : Config deleteMachine :=
    ⟨0,⟨beforeCells ++ [.blank],removed::suffix ++ List.replicate n .blank⟩⟩
  let mid : Tape := ⟨part ++ [.blank],.blank::trail⟩
  have hd := delete_pass_padded removed (beforeCells ++ [.blank]) suffix hr n
  have small : run deleteMachine (3*suffix.length+3) start = none := hd.1
  have agree : run deleteMachine ((3*suffix.length+3)+1) start = some (true,mid) := by
    simpa only [mid, part, trail, List.append_assoc, ← nonzero_padding n] using hd.2
  have grow : ∀ a ∈ part, a ≠ .blank := by
    intro a ha
    rcases List.mem_append.mp ha with ha | ha
    · exact hr a (by simpa using ha)
    · exact hl a ha
  have present : part ≠ [] := by
    intro e
    exact hp (List.append_eq_nil_iff.mp e).2
  have early := rewind_from_blank_short part [] trail present grow
  have final := rewind_from_blank_run part [] trail present grow
  have fuse (fuel : Nat) := sequence_exact deleteMachine rewindFromBlankMachine
    (3*suffix.length+3) start mid small agree (List.cons_ne_nil _ _) fuel
  have lengths : part.length = beforeCells.length + suffix.length := by
    simp [part, Nat.add_comm]
  have shortFuel : beforeCells.length + 4*suffix.length + 7 =
        ((3*suffix.length+3)+1)+(part.length+3) := by rw [lengths]; omega
  have fullFuel : beforeCells.length + 4*suffix.length + 8 =
        ((3*suffix.length+3)+1)+(part.length+4) := by rw [lengths]; omega
  constructor
  · rw [shortFuel]
    exact (fuse (part.length+3)).trans early
  · rw [fullFuel]
    apply (fuse (part.length+4)).trans
    simpa only [mid, part, List.reverse_append, List.reverse_reverse, List.nil_append,
      List.append_assoc, trail, ← nonzero_padding n] using final

#print axioms delete_rewind_padded

end Roadmap45.SCopyMovement
