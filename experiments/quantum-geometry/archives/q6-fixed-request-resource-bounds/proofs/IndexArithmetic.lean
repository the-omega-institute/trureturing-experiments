import CountedRightEntry
import Mathlib.Tactic.Ring
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option maxRecDepth 8192

namespace D5.S0.Computability.WordNetwork.Q6After500

open BiTagPhases
open private extendUsed from D5.S0.Computability.WordNetwork.BiTagPhaseIndexPrint

/-- Unindexed production cells and the number of later dividers crossed by
each cell, counted without copying the tape. -/
def greenCells : List (List Complexity.Symbol) → Nat
  | [] => 0
  | block :: rest => block.length + greenCells rest

def markedCrossings : List (List Complexity.Symbol) → Nat
  | [] => 0
  | block :: rest => (rest.length + 1) * block.length + markedCrossings rest

theorem dividerTicksExact (used : List Complexity.Symbol) (blocks : List (List Complexity.Symbol)) :
    indexTicks used blocks =
      (blocks.length + 1) * (2 * used.length + 2 * blocks.length + 3) + 2 * markedCrossings blocks := by
  induction blocks generalizing used with
  | nil => simp [indexTicks, markedCrossings]
  | cons block rest ih =>
    simp only [indexTicks, ih, extendUsed, markedCrossings, List.length_cons, List.length_append]
    ring

theorem coveredCellsExact (used : List Complexity.Symbol) (blocks : List (List Complexity.Symbol)) :
    (covered used blocks).length = used.length + 2 * (blocks.length + 1) + greenCells blocks := by
  induction blocks generalizing used with
  | nil => simp [covered, extendUsed, greenCells]
  | cons block rest ih =>
    simp only [covered, ih, extendUsed, greenCells, List.length_cons, List.length_append]
    omega

theorem dividerCellsExact (left : List Complexity.Symbol) (blocks : List (List Complexity.Symbol)) :
    (dividers left blocks).length = left.length + blocks.length + greenCells blocks := by
  induction blocks with
  | nil => simp [dividers, greenCells]
  | cons block rest ih =>
    simp only [dividers, ih, greenCells, List.length_cons, List.length_append]
    omega

#print axioms dividerTicksExact
#print axioms coveredCellsExact
#print axioms dividerCellsExact
end D5.S0.Computability.WordNetwork.Q6After500
