import ASTFieldMap
import ASTTableVisit

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ASTTableCapacity

open D5.S0.Rewriting
open P4PreparedEliminationRoot (A C rows Γ raw)
open TypeFieldSequence (pack)

theorem producerAtCap :
    P4OrderedASTTable.produce.evaln GuardBounds.cap PositiveFrontCapacity.orderedStack =
      some (Nat.pair (pack rows) (pack Γ)) :=
  producer_at_table orderedAtCap (table_at_walk actualVisits)

theorem reportTableAtCap :
    P4RawTwoRoundReport.prepare.evaln GuardBounds.cap raw = some ReportRoute.original := by
  have fields := PositiveFrontCapacity.readerAtCap.trans (congrArg some stackIdentity)
  exact ReportRoute.table_at_cap fields (stackIdentity ▸ producerAtCap)

theorem tableWireValue :
    Nat.pair (pack rows) (pack Γ) =
      2958472617045930847645740282480263300627622278500138729008183300231449470241046172298911300544783331240601837081679222234278761543520028748424806398975182987529799632421632767649257519625264410347425548 ∧
    (pack rows).size = 335 ∧ (pack Γ).size = 84 := by
  decide +kernel

#print axioms producerAtCap
#print axioms reportTableAtCap
#print axioms tableWireValue
end Roadmap45.ASTTableCapacity
