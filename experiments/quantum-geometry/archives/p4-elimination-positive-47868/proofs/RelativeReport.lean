import LeafRanks
import ReportAssembly

set_option autoImplicit false
set_option exponentiation.threshold 4096
namespace Roadmap45.RelativeRuleBudget

open D5.S0.Rewriting
open GuardBounds (cap)

theorem original_report_at_capacity :
    P4TwoRoundReport.produce.evaln cap ReportRoute.original = some ReportRoute.digit :=
  ReportRoute.report_at_cap relative_at_capacity

#print axioms original_report_at_capacity
end Roadmap45.RelativeRuleBudget
