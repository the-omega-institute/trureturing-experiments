import ReportAssembly
import ScanActionCapacity
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open P4PreparedEliminationRoot (raw rows Γ)
open TypeFieldSequence (pack)
open RandomAccessTape (Window)
open IndexedWindow (positive resultWire CheckerPath NormalPath)
open GuardBounds (cap subject reportArg replayReceipt)
open PositiveFrontCapacity (secondScanFrame orderedStack materialEnd contextBuildInput contextFrame)
open private Scalar.code from D5.S0.Rewriting.TypedSKRunCode
open private buildFast from FastContextJoin
open private scan finish from WideElimFrame
open private relativeRule from TwoRoundReport
open private finishClosed from ContextWidthCapacity

/-- The two visits already verified at the original input lead to the
same ordered stack as the AST and context readers use. -/
theorem stack_at_cap
    (rest : (Scalar.code (scan 2 78)).evaln cap secondScanFrame = some materialEnd) :
    P4BoundedOrderedFields.reader.evaln cap raw = some orderedStack := by
  rw [PositiveFrontCapacity.readerAfterTwoVisits, rest, Option.bind_some]
  exact finishClosed (by unfold P4Radix.LoadCheck.B; decide +kernel)

/-- The remaining computation obligations are isolated as actual calls
of the original Code, all with the original fixed cap. -/
theorem exact_wire {q : Nat → Word} {w : Nat → Window} {last : Word} {final : Window}
    (c : CheckerPath q w) (l : NormalPath last final)
    (rest : (Scalar.code (scan 2 78)).evaln cap secondScanFrame = some materialEnd)
    (asts : P4OrderedASTTable.produce.evaln cap orderedStack = some (Nat.pair (pack rows) (pack Γ)))
    (rule : relativeRule.evaln cap rootWorld = some 4)
    (built : (Scalar.code buildFast).evaln cap contextBuildInput = some contextFrame)
    (term : FastFromReport.fromReport.evaln cap reportArg = some subject)
    (claim : ClaimRepair.claimFrame.evaln cap raw = some 966)
    (strip : (BinaryStrip.run 6).evaln cap (Nat.pair 38 subject) = some 444155640) :
    positive.evaln cap raw = some resultWire := by
  have fields := stack_at_cap rest
  have same : orderedStack = P4OrderedASTTable.observed := by decide +kernel
  have width := PositiveFrontCapacity.widthAfterReaderAndBuild fields built
  rw [same] at fields asts
  have report := report_at_cap rule
  have wire := FixedGuardCapacity.guard_at_cap claim strip
  exact IndexedWindow.positive_at_cap c l (table_at_cap fields asts) report term width (by rw [wire]; rfl)

#print axioms stack_at_cap
#print axioms exact_wire
end Roadmap45.ReportRoute
