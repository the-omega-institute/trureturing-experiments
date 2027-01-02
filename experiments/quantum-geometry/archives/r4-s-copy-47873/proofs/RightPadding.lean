import D5.S0.Computability.BinaryMachine.Machine
import Lean.Elab.Tactic.Omega

set_option autoImplicit false

namespace Roadmap45.SCopyMovement

open Complexity

/-- The represented right tail is extended by exactly this many blanks.
The represented left list and the scanned position stay fixed. -/
def pad (t : Tape) (n : Nat) : Tape :=
  ⟨t.left, t.right ++ List.replicate n .blank⟩

private theorem read_pad (t : Tape) (n : Nat) : (pad t n).read = t.read := by
  cases t with
  | mk l r =>
    cases r with
    | nil => cases n <;> rfl
    | cons a rest => rfl

/-- Every physical continuing tick writes before moving. Only a write into
an implicit right cell consumes one of the extra represented blanks. -/
def remaining (t : Tape) (n : Nat) : Nat :=
  if t.right.isEmpty then n-1 else n

private theorem write_pad (t : Tape) (w : Symbol) (n : Nat) :
    (pad t n).write w = pad (t.write w) (remaining t n) := by
  cases t with
  | mk l r =>
    cases r with
    | nil => cases n <;> rfl
    | cons a rest => rfl

private theorem move_pad (t : Tape) (d : Move) (n : Nat) (hne : t.right ≠ []) :
    (pad t n).move d = pad (t.move d) n := by
  rcases t with ⟨l,r⟩
  cases r with
  | nil => exact (hne rfl).elim
  | cons a rest => cases d <;> cases l <;> rfl

theorem continue_pad (t : Tape) (w : Symbol) (d : Move) (n : Nat) :
    ((pad t n).write w).move d = pad ((t.write w).move d) (remaining t n) := by
  rw [write_pad]
  apply move_pad
  exact List.cons_ne_nil _ _

/-- One source replay with a remaining explicit right-padding counter. -/
def runPadded (m : Machine) : Nat → Config m → Nat → Option (Bool × Tape × Nat)
  | 0, _, _ => none
  | fuel+1, c, n =>
    match m.code c.state c.tape.read with
    | .halt b => some (b,c.tape,n)
    | .step w d next =>
      runPadded m fuel ⟨next,(c.tape.write w).move d⟩ (remaining c.tape n)

/-- The padding counter recovers the complete right representation and the
source fuel boundary without invoking semantic tape equivalence. -/
theorem run_padded (m : Machine) (fuel : Nat) (c : Config m) (n : Nat) :
    run m fuel ⟨c.state,pad c.tape n⟩ =
      (runPadded m fuel c n).map (fun (b,t,p) => (b,pad t p)) := by
  induction fuel generalizing c n with
  | zero => rfl
  | succ fuel ih =>
    simp only [run, runPadded, read_pad]
    cases h : m.code c.state c.tape.read with
    | halt b => rfl
    | step w d next =>
      change run m fuel ⟨next,((pad c.tape n).write w).move d⟩ = _
      rw [continue_pad]
      exact ih ⟨next,(c.tape.write w).move d⟩ (remaining c.tape n)

example : ((pad ⟨[],[]⟩ 2).write (.bit true)).move .left =
    pad (((⟨[],[]⟩ : Tape).write (.bit true)).move .left) 1 := by
  exact continue_pad ⟨[],[]⟩ (.bit true) .left 2

example : ((pad ⟨[],[.sep]⟩ 2).write (.bit true)).move .right =
    pad (((⟨[],[.sep]⟩ : Tape).write (.bit true)).move .right) 2 := by
  exact continue_pad ⟨[],[.sep]⟩ (.bit true) .right 2

#print axioms continue_pad
#print axioms run_padded

end Roadmap45.SCopyMovement
