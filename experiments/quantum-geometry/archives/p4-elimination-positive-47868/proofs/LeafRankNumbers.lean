import LeafRow
import LeafRankEquality

set_option autoImplicit false
set_option exponentiation.threshold 4096
namespace Roadmap45.RelativeRuleBudget

open D5.S0.Rewriting
open P4PreparedEliminationRoot (rows A)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open P4Radix.LoadCheck (B)
open private P4ShallowOrdinal.cursor P4ShallowOrdinal.step matchPos needleValue headAst P4ShallowOrdinal.remaining from ShallowOrdinal
open private Scalar.value from D5.S0.Rewriting.TypedSKRunCode

def leafNeedle (j : Nat) : TypedSK.Ty := .arr (domainType j) A
def leafRank (j t : Nat) := if j < 2 ∧ j+2 ≤ t then j+2 else 0
def leafOrdinal (j t : Nat) := if j < 2 ∧ j+2 ≤ t then j+1 else t
def leafCursor (j t : Nat) :=
  P4ShallowOrdinal.cursor (ast (leafNeedle j)) (rows.drop (leafOrdinal j t)) (leafOrdinal j t) (leafRank j t)

theorem cursor_data (j t : Nat) (hj : j < 3) (ht : t ≤ 3) : B 900 (leafCursor j t) := by
  interval_cases j <;> interval_cases t <;> unfold B <;> decide +kernel

theorem cursor_transition (j t : Nat) (hj : j < 3) (ht : t < 3) :
    Scalar.value P4ShallowOrdinal.step (leafCursor j t) = leafCursor j (t+1) := by
  interval_cases j <;> interval_cases t <;> decide +kernel

theorem rank_table (j : Nat) (hj : j < 3) : Scalar.value matchPos (leafCursor j 3) = rankResult j := by
  interval_cases j <;> decide +kernel

theorem cursor_mark (j t : Nat) (hj : j < 3) (ht : t < 3) :
    B 512 (Scalar.value matchPos (leafCursor j t)) := by
  interval_cases j <;> interval_cases t <;> unfold B <;> decide +kernel

theorem cursor_list (j t : Nat) (hj : j < 3) (ht : t < 3) :
    B 512 (Scalar.value P4ShallowOrdinal.remaining (leafCursor j t)) := by
  interval_cases j <;> interval_cases t <;> unfold B <;> decide +kernel

theorem cursor_operands (j t : Nat) (hj : j < 3) (ht : t < 3) :
    B 128 (Scalar.value needleValue (leafCursor j t)) ∧
      B 128 (Scalar.value headAst (leafCursor j t)) := by
  interval_cases j <;> interval_cases t <;> unfold B <;> decide +kernel

theorem cursor_input (j : Nat) (hj : j < 3) :
    Nat.pair (pack rows) (Nat.pair (ast (leafNeedle j)) 3) = rankInput j ∧
      leafCursor j 0 = P4ShallowOrdinal.cursor (ast (leafNeedle j)) rows 0 0 := by
  interval_cases j <;> decide +kernel

#print axioms cursor_data
#print axioms cursor_transition
#print axioms rank_table
end Roadmap45.RelativeRuleBudget
