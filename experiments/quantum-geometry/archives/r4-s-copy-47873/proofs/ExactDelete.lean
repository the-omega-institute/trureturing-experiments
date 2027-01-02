import ExactMacro

set_option autoImplicit false

namespace Roadmap45.SCopyMovement

open Complexity
open Complexity.StackCompiler
  (deleteMachine deleteCarryState delete_code_start delete_code_read delete_code_carry
   delete_code_advance delete_code_clear delete_code_halt)

private theorem resume {m : Machine} (fuel : Nat) (c : Config m)
    (w : Symbol) (d : Move) (q : Fin (m.states+1))
    (row : m.code c.state c.tape.read = .step w d q) :
    run m (fuel+1) c = run m fuel ⟨q,(c.tape.write w).move d⟩ := by
  rw [run,row]


/-- The delete pass preserves the suffix and its finite representation. Its
two final blank cells are mandatory, and any additional represented blanks
remain. The pair proves the first successful scan rather than a sufficient
bound. -/
theorem delete_shift_padded (placeholder : Symbol) (left right : List Symbol)
    (h : ∀ a ∈ right, a ≠ .blank) (n : Nat) :
    let input : Config deleteMachine :=
      ⟨1, ⟨placeholder :: left, right ++ List.replicate n .blank⟩⟩
    let output : Tape := ⟨right.reverse ++ left, List.replicate (max 2 (n+1)) .blank⟩
    run deleteMachine (3 * right.length + 2) input = none ∧
    run deleteMachine (3 * right.length + 3) input = some (true,output) := by
  induction right generalizing placeholder left with
  | nil =>
    cases n with
    | zero =>
      exact ⟨rfl,rfl⟩
    | succ n =>
      cases n with
      | zero => exact ⟨rfl,rfl⟩
      | succ n =>
        have hm : max 2 (n+1+1+1) = n+1+1+1 := Nat.max_eq_right (by omega)
        simp only [hm, List.length_nil, Nat.mul_zero, List.nil_append, List.reverse_nil, List.replicate_succ]
        exact ⟨rfl,rfl⟩
  | cons a rest ih =>
    have ha : a ≠ .blank := h a (by simp)
    have hr : ∀ b ∈ rest, b ≠ .blank := fun b hb => h b (by simp [hb])
    have runThree (fuel : Nat) :
        run deleteMachine (fuel+3)
          ⟨1, ⟨placeholder::left, a::(rest ++ List.replicate n .blank)⟩⟩ =
        run deleteMachine fuel
          ⟨1, ⟨a::a::left, rest ++ List.replicate n .blank⟩⟩ := by
      let aTail := rest ++ List.replicate n .blank
      have one : run deleteMachine ((fuel+2)+1) ⟨1,⟨placeholder::left,a::aTail⟩⟩ =
          run deleteMachine (fuel+2) ⟨deleteCarryState a,⟨left,placeholder::a::aTail⟩⟩ := by
        refine resume (m := deleteMachine) _ _ a .left (deleteCarryState a) ?_
        simp [Tape.read, ha]
      have two : run deleteMachine ((fuel+1)+1)
          ⟨deleteCarryState a,⟨left,placeholder::a::aTail⟩⟩ =
          run deleteMachine (fuel+1) ⟨2,⟨a::left,a::aTail⟩⟩ := by
        refine resume (m := deleteMachine) _ _ a .right 2 ?_
        exact delete_code_carry a placeholder
      have three : run deleteMachine (fuel+1) ⟨2,⟨a::left,a::aTail⟩⟩ =
          run deleteMachine fuel ⟨1,⟨a::a::left,aTail⟩⟩ := by
        refine resume (m := deleteMachine) _ _ a .right 1 ?_
        exact delete_code_advance a
      exact one.trans (two.trans three)
    have times (k : Nat) : 3 * (a::rest).length + k = (3 * rest.length + k)+3 := by
      simp only [List.length_cons]
      omega
    dsimp only
    rw [times 2, times 3, List.cons_append, runThree, runThree]
    simpa only [List.reverse_cons, List.append_assoc, List.singleton_append] using
      ih a (a :: left) hr

theorem delete_pass_padded (removed : Symbol) (left right : List Symbol)
    (h : ∀ a ∈ right, a ≠ .blank) (n : Nat) :
    let input : Config deleteMachine :=
      ⟨0, ⟨left, removed :: right ++ List.replicate n .blank⟩⟩
    let output : Tape := ⟨right.reverse ++ left, List.replicate (max 2 (n+1)) .blank⟩
    run deleteMachine (3 * right.length + 3) input = none ∧
    run deleteMachine (3 * right.length + 4) input = some (true, output) := by
  have first (fuel : Nat) :
      run deleteMachine (fuel+1)
        ⟨0,⟨left,removed::right ++ List.replicate n .blank⟩⟩ =
      run deleteMachine fuel ⟨1,⟨removed::left,right ++ List.replicate n .blank⟩⟩ := rfl
  dsimp only
  rw [show 3*right.length+3 = (3*right.length+2)+1 by omega, first]
  constructor
  · exact (delete_shift_padded removed left right h n).1
  · exact (first (3*right.length+3)).trans (delete_shift_padded removed left right h n).2

#print axioms delete_shift_padded
#print axioms delete_pass_padded

end Roadmap45.SCopyMovement
