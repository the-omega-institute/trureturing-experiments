import Lean.Elab.Tactic.Omega

set_option autoImplicit false

namespace Q6.TerminalCost

/-- The numeric consequences of the certified label lower bound, original
alphabet and control sizes, and the ordered divider-loop cost. The two
inputs `spacers` and `weight` can take their actual values without any
monotonicity assumption about the preceding execution. -/
theorem indexFloor (labels spacers dividers weight steps : Nat) (labelsLower : 110 ≤ labels)
    (dividerCount : dividers = 30024 * (1254 * labels + 3) + 5)
    (indexAndEntry : steps = dividers * (4 * spacers + 2 * dividers + 1) + 2 * weight + 1) :
    4141600637 ≤ dividers ∧ 34305711676939212176 ≤ steps ∧ 2^64 < steps ∧
    ∀ objects, steps ≤ 55 * objects → 623740212307985676 ≤ objects := by
  have countLower : 4141600637 ≤ dividers := by omega
  have factors : 4141600637 * (2 * 4141600637 + 1) ≤ dividers * (2 * dividers + 1) :=
    Nat.mul_le_mul countLower (by omega)
  have extraSpacers : dividers * (2 * dividers + 1) ≤ dividers * (4 * spacers + 2 * dividers + 1) :=
    Nat.mul_le_mul_left dividers (by omega)
  have movesLower : 34305711676939212176 ≤ steps := calc
    34305711676939212176 = 4141600637 * (2 * 4141600637 + 1) + 1 := by decide +kernel
    _ ≤ dividers * (4 * spacers + 2 * dividers + 1) + 1 :=
      Nat.add_le_add_right (Nat.le_trans factors extraSpacers) 1
    _ ≤ steps := by omega
  refine ⟨countLower, movesLower, Nat.lt_of_lt_of_le (by decide +kernel) movesLower, ?_⟩
  intro objects enough
  omega

#print axioms indexFloor
end Q6.TerminalCost
