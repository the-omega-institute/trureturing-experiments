import LedgerRowsData
import Batteries.Tactic.OpenPrivate
import D5.S0.Computability.BinaryMachine.ControlQuotient

set_option autoImplicit false
set_option maxRecDepth 4096

namespace Roadmap45.SCopyMovement

open D5.S0.Rewriting.TypedSKSharedLoop (machine)
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open private checked_at from D5.S0.Computability.BinaryMachine.ControlQuotient

def rowOK (i : Nat) : Bool :=
  if h : i < 305 then decide (rows ⟨i,h⟩ = machine.code ⟨i,h⟩) else false

private theorem allRows : Checked rowOK 0 305 :=
  .join 0 128 177
    (.join 0 64 64 (.block 0 64 (by decide +kernel)) (.block 64 64 (by decide +kernel)))
    (.join 128 128 49
      (.join 128 64 64 (.block 128 64 (by decide +kernel)) (.block 192 64 (by decide +kernel)))
      (.block 256 49 (by decide +kernel)))

theorem rows_exact (q : Fin (machine.states+1)) : rows q = machine.code q := by
  have hq : q.val < 305 := q.isLt
  have h := checked_at allRows q.val hq
  simp only [Nat.zero_add, rowOK, dite_eq_left hq, decide_eq_true_eq] at h
  have eq : (⟨q.val,hq⟩ : Fin (machine.states+1)) = q := Fin.ext rfl
  rw [eq] at h
  exact h
#print axioms rows_exact

end Roadmap45.SCopyMovement
