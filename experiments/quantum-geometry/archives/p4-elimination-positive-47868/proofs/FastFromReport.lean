import FastContextJoin
import PreparedEliminationRoot

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.FastFromReport

open Nat.Partrec (Code)
open D5.S0.Rewriting
open TypedSK (Ty)
open TypedSKCodec (encodeInput encodeResult putTokens termTokens)
open TypedSKGoalCodec (encode)
open P4PreparedEliminationRoot
open private takeReport from PreparedEliminationRoot
open private comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode

/-- Consume the prepared-search report and the original raw request. -/
def fromReport : Code :=
  .comp Roadmap45.FastContextJoin.join
    (.comp (.pair .left (.comp payload .right)) (.pair .left takeReport))

theorem from_report (table ctx : List Ty) (r j : Nat) (b a : Ty)
    (domain : table[j]? = some b) (goal : table[0]? = some a)
    (enough : ctx.length ≤ (encode ctx a).unpair.1)
    (fn : Ty.arr b a ∈ ctx) (arg : b ∈ ctx)
    (width : (encode ctx a).unpair.1 ≤ 80)
    (fields : ∀ t ∈ a :: ctx, (encodeResult (.accepted t)).length ≤ 20) :
    fromReport.eval (reportInput (encode ctx a) table ctx (Nat.pair r (j+3))) =
      Part.some (TypedSKValueCodec.bitCode (encodeInput ctx (applicationTerm ctx b a))) := by
  simp only [fromReport, takeReport, reportInput, comp_eval, pair_eval, left_eval, right_eval,
    Nat.unpair_pair, Part.bind_some, Part.map_some]
  have term := payload_exact table ctx _ j b a domain goal enough fn arg
  unfold input at term
  rw [term, Part.map_some, Part.bind_some,
    Roadmap45.FastContextJoin.exact_join _ _ _ width fields]

theorem fixed : fromReport.eval (reportInput raw rows Γ (Nat.pair (Nat.pair 2 marks) 4)) =
    Part.some (TypedSKValueCodec.bitCode (encodeInput Γ root)) := by
  rw [← raw_request]
  have fields : ∀ t ∈ A :: Γ, (encodeResult (.accepted t)).length ≤ 20 := by
    intro t ht
    simp only [Γ, List.mem_cons, List.not_mem_nil, or_false] at ht
    rcases ht with rfl | rfl | rfl <;> decide +kernel
  exact from_report rows Γ (Nat.pair 2 marks) 1 B A rfl rfl
    (by decide +kernel) (by decide +kernel) (by decide +kernel) (by decide +kernel) fields

#print axioms from_report
#print axioms fixed

end Roadmap45.FastFromReport
