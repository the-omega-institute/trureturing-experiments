import RelativeIntro
import RelativeItems
import RelativeRow

set_option autoImplicit false
set_option exponentiation.threshold 4096
namespace Roadmap45.RelativeRuleBudget

open Nat.Partrec (Code)
open D5.S0.Rewriting
open ReportRoute (rootWorld)
open GuardBounds (cap)
open private relativeRule from TwoRoundReport
open private produce from ShallowRuleRow
open private item from CompactPriority
open private Scalar.code from D5.S0.Rewriting.TypedSKRunCode

/-- The fixed relative rule. Preparation, bit reversal, row width, row selection,
hypothesis rejection, introduction selection, and the priority loop are
proved. These assumptions are only the bounded calls to the original leaves. -/
theorem relative_at_cap
    (row : (Scalar.code produce).evaln cap rowScanArgs = some rowWire)
    (introDomain : P4CompactRowRead.read.evaln cap (columnArgs 0) = some 1)
    (introResult : P4CompactRowRead.read.evaln cap (columnArgs 1) = some 1)
    (predOne : P4PairPredecessor.code.evaln cap 1 = some 0)
    (items : ∀ j < 3, (Scalar.code item).evaln (cap-4) (itemArgs j) = some (itemAnswer j)) :
    relativeRule.evaln cap rootWorld = some 4 :=
  relative_of_scans (row_of_produce row) (intro_of_columns introDomain introResult predOne)
    (elim_of_items items)

#print axioms relative_at_cap
end Roadmap45.RelativeRuleBudget
