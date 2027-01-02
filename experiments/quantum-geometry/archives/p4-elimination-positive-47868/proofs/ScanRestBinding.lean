import ScanRestSegments

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.PositiveFrontCapacity

open D5.S0.Rewriting
open P4PreparedEliminationRoot (raw)

private def closedAt (j : Nat) : Nat := (slotAt j).number.unpair.2.unpair.2

theorem closedFieldValues :
    closedAt 9 = 993 ∧ closedAt 34 = 17626675917976 ∧
    closedAt 73 = 310699703917355132077877845 ∧
    closedAt 78 = 310699703917355132077877845 ∧
    orderedStack = 310699703917355132077877845 ∧ orderedStack.size = 89 := by
  decide +kernel

theorem readerNumberAtCap :
    P4BoundedOrderedFields.reader.evaln GuardBounds.cap raw =
      some 310699703917355132077877845 :=
  readerAtCap.trans (congrArg some closedFieldValues.2.2.2.2.1)

private def actionInputAt (j : Nat) : Nat :=
  Nat.pair (rawBit (j+2)).toNat (slotAt j).number

/-- Exact maxima for original resident and action-input frames. The action
range stops before padding, where the original action arm is skipped. -/
theorem observedWidths :
    (∀ j : Fin 79, (scanFrameAt j.val).size ≤ 705) ∧ (scanFrameAt 73).size = 705 ∧
    (∀ j : Fin 73, (actionInputAt j.val).size ≤ 353) ∧ (actionInputAt 34).size = 353 := by
  decide +kernel

#print axioms closedFieldValues
#print axioms readerNumberAtCap
#print axioms observedWidths

end Roadmap45.PositiveFrontCapacity
