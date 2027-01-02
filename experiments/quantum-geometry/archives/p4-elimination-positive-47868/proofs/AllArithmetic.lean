import ASTTableBinding
import RelativeReport
import TermContextV2
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open P4PreparedEliminationRoot (raw)
open RandomAccessTape (Window)
open IndexedWindow (positive resultWire CheckerPath NormalPath)
open GuardBounds (cap subject reportArg)
open private relativeRule from TwoRoundReport

theorem from_raw_at_cap :
    P4RawTwoRoundReport.produce.evaln cap raw = some digit :=
  prepared_report ASTTableCapacity.producerAtCap RelativeRuleBudget.relative_at_capacity

theorem with_term {q : Nat → Word} {w : Nat → Window} {last : Word} {final : Window}
    (c : CheckerPath q w) (l : NormalPath last final)
    (term : FastFromReport.fromReport.evaln cap reportArg = some subject) :
    positive.evaln cap raw = some resultWire :=
  remaining_calls c l ASTTableCapacity.producerAtCap RelativeRuleBudget.relative_at_capacity
    ContextBuild.buildAtCap term (claim_at_cap residue_at)

#print axioms from_raw_at_cap
#print axioms with_term
end Roadmap45.ReportRoute
