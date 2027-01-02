import RowCertificate

set_option autoImplicit false

namespace Roadmap45.IdentityCertificate
open D5.S0.Computability
open Complexity (Machine Config)
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)

private theorem same_run {m m' : Machine} (same : m' = m) (fuel : Nat)
    (c : Config m) (c' : Config m') (state : c'.state.val = c.state.val)
    (tape : c'.tape = c.tape) :
    Complexity.run m' fuel c' = Complexity.run m fuel c := by
  subst m'
  have configs : c' = c := by
    cases c'
    cases c
    simp only [Config.mk.injEq]
    exact ⟨Fin.ext state,tape⟩
  rw [configs]

theorem gathered_run (m : Machine) (pages : Array Nat)
    (checked : Checked (rowOK m pages) 0 (m.states+1))
    (fuel : Nat) (c : Config m) :
    Complexity.run (gathered m pages) fuel ⟨c.state,c.tape⟩ = Complexity.run m fuel c :=
  same_run (gathered_eq m pages checked) fuel c ⟨c.state,c.tape⟩ rfl rfl

theorem gathered_boundary (m : Machine) (pages : Array Nat)
    (checked : Checked (rowOK m pages) 0 (m.states+1)) (blocks : List Nat)
    (start : Config m) {b : Bool} {out : List Bool}
    (witness : atBoundary (gathered m pages) blocks ⟨start.state,start.tape⟩ = some (b,out)) :
    let n := (blocks.map (fun i => 2^i)).sum
    Complexity.run m n start = none ∧ readSource (Complexity.run m (n+1) start) = .ok (b,out) := by
  have both := boundary (gathered m pages) blocks ⟨start.state,start.tape⟩ b out witness
  dsimp only at both ⊢
  rw [gathered_run m pages checked, gathered_run m pages checked] at both
  exact both

#print axioms gathered_boundary
end Roadmap45.IdentityCertificate
