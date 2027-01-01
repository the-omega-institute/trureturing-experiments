import CountedRightEntry
import IndexArithmetic
import ArithmeticFloor

set_option autoImplicit false
set_option maxRecDepth 8192
set_option maxHeartbeats 140000

namespace D5.S0.Computability.WordNetwork.Q6After500

open BiTagInput BiTagPhases
open BiTagUniversalReduction (sourceControl sourceNativeStates)
open TerminalOnlyObstruction (afterMoves)

theorem terminalTagRightEntryFloor (t : NumberTape) (u : Nat) (labelsLower : 110 ≤ sourceNativeStates) :
    ∃ (steps : Nat) (marks data : List Complexity.Symbol),
      34305711676939212176 ≤ steps ∧ 2^64 < steps ∧
      (∀ objects, steps ≤ 55 * objects → 623740212307985676 ≤ objects) ∧
      afterMoves steps (tagReady originalInput u finalTag (finalPayload t)) =
        some (rightPrintEntry marks data) := by
  obtain ⟨blocks, marks, data, count, path⟩ := terminalTagCountedRightEntry t u
  let used := List.replicate (2 * u) g
  have controls : sourceControl = 1254 * sourceNativeStates := by
    change sourceNativeStates * 1254 = 1254 * sourceNativeStates
    exact Nat.mul_comm _ _
  have actualRows :
      blocks.length + 1 = 30024 * (1254 * sourceNativeStates + 3) + 5 := by
    rw [controls] at count
    exact count
  have measure := dividerTicksExact used blocks
  change indexTicks used blocks =
    (blocks.length + 1) * (2 * (List.replicate (2 * u) g).length + 2 * blocks.length + 3) +
      2 * markedCrossings blocks at measure
  rw [List.length_replicate] at measure
  have inner : 2 * (2 * u) + 2 * blocks.length + 3 = 4 * u + 2 * (blocks.length + 1) + 1 := by omega
  rw [inner] at measure
  have floor := Q6.TerminalCost.indexFloor sourceNativeStates u (blocks.length + 1)
    (markedCrossings blocks) (indexTicks used blocks + 1) labelsLower
    actualRows (congrArg (fun n : Nat => n + 1) measure)
  exact ⟨_, marks, data, floor.2.1, floor.2.2.1, floor.2.2.2, path⟩

#print axioms terminalTagRightEntryFloor
end D5.S0.Computability.WordNetwork.Q6After500
