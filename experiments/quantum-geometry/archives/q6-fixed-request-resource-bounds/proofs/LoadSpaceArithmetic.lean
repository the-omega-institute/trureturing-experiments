import Lean.Elab.Tactic.Omega

set_option autoImplicit false

namespace Q6.ResourceArchive

theorem leftTableAt110 : (12 * 3753) * 3753 * (1254 * 110 + 1) = 23314802717628 := by
  decide +kernel

theorem loadedCellsFloor (leftLength rightLength : Nat)
    (leftFloor : (12 * 3753) * 3753 * (1254 * 110 + 1) ≤ leftLength)
    (rightHeaderFloor : 37037 ≤ rightLength) : 23314802754665 ≤ leftLength + rightLength := by
  rw [leftTableAt110] at leftFloor
  exact Nat.add_le_add leftFloor rightHeaderFloor

#print axioms leftTableAt110
#print axioms loadedCellsFloor
end Q6.ResourceArchive
