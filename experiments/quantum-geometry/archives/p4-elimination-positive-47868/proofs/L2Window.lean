import IndexedProgram
import D5.S0.Rewriting.TypedSKExecutableAcceptance

set_option autoImplicit false

namespace Roadmap45.RandomAccessTape

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (normalizingTarget)

/-- The actual L2 loader keeps its explicit left blank and all six register
delimiters, for every input bit list. -/
theorem normalizing_initial_layout (input : List Bool) :
    (normalizingTarget.initial input).tape.left = [0] ∧
    (normalizingTarget.initial input).tape.right =
      3 :: input.map (fun b => if b then 2 else 1) ++ List.replicate 5 3 := by
  constructor
  · rfl
  · change ((Complexity.StackCompiler.stackPrefix
      (List.ofFn fun j : Fin 5 => if j = 0 then input else [])) ++
        [Complexity.Symbol.sep]).map encodeCell = _
    simp only [List.ofFn_succ, Fin.succ_ne_zero, ite_false, ite_true,
      List.ofFn_zero, Complexity.StackCompiler.stackPrefix, List.nil_append,
      List.map_append, List.map_cons, List.map_nil, List.map_map]
    have enc : (encodeCell ∘ Complexity.Symbol.bit) = (fun b => if b then 2 else 1) := by
      funext b
      cases b <;> rfl
    rw [enc]
    simp only [List.cons_append, List.append_assoc]
    rfl

theorem normalizing_initial_window (input : List Bool) (capacity head : Nat)
    (leftRoom : 1 ≤ head) (rightRoom : head + (input.length + 6) ≤ capacity) :
    let original := normalizingTarget.initial input
    let w := Window.place original.tape capacity head
    w.Invariant ∧ Config.mk original.state w.toTape = original := by
  let original := normalizingTarget.initial input
  have layout := normalizing_initial_layout input
  have left : original.tape.left.length ≤ head := by
    change (normalizingTarget.initial input).tape.left.length ≤ head
    rw [layout.1]
    exact leftRoom
  have right : head + original.tape.right.length ≤ capacity := by
    change head + (normalizingTarget.initial input).tape.right.length ≤ capacity
    rw [layout.2]
    simpa [Nat.add_assoc] using rightRoom
  have same := Window.place_exact original.tape capacity head left right
  change (Window.place original.tape capacity head).Invariant ∧
    Config.mk original.state (Window.place original.tape capacity head).toTape = original
  rw [same]
  exact ⟨Window.place_invariant _ _ _ left right, rfl⟩

#print axioms normalizing_initial_layout
#print axioms normalizing_initial_window

end Roadmap45.RandomAccessTape
