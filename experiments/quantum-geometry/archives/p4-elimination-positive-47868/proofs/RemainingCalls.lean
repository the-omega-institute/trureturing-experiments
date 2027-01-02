import StripCapacity
import PositiveCertificate
import ScanRestBinding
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
open GuardBounds (cap subject reportArg)
open PositiveFrontCapacity (orderedStack contextBuildInput contextFrame scanRest readerAtCap)
open private Scalar.code from D5.S0.Rewriting.TypedSKRunCode
open private buildFast from FastContextJoin
open private relativeRule from TwoRoundReport

theorem prepared_report
    (asts : P4OrderedASTTable.produce.evaln cap orderedStack = some (Nat.pair (pack rows) (pack Γ)))
    (rule : relativeRule.evaln cap rootWorld = some 4) :
    P4RawTwoRoundReport.produce.evaln cap raw = some digit := by
  have same : orderedStack = P4OrderedASTTable.observed := by decide +kernel
  have fields := readerAtCap
  rw [same] at fields asts
  have argument := table_at_cap fields asts
  rw [P4RawTwoRoundReport.produce, P4Radix.Checker.Wide.evaln_comp_frame, argument, Option.bind_some]
  exact report_at_cap rule

theorem remaining_calls {q : Nat → Word} {w : Nat → Window} {last : Word} {final : Window}
    (c : CheckerPath q w) (l : NormalPath last final)
    (asts : P4OrderedASTTable.produce.evaln cap orderedStack = some (Nat.pair (pack rows) (pack Γ)))
    (rule : relativeRule.evaln cap rootWorld = some 4)
    (built : (Scalar.code buildFast).evaln cap contextBuildInput = some contextFrame)
    (term : FastFromReport.fromReport.evaln cap reportArg = some subject)
    (claim : ClaimRepair.claimFrame.evaln cap raw = some 966) :
    positive.evaln cap raw = some resultWire :=
  exact_wire c l scanRest asts rule built term claim strip_at_cap

#print axioms prepared_report
#print axioms remaining_calls
end Roadmap45.ReportRoute
