import PreparedPositiveHandoff
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.ContextWidthRepair

open Nat.Partrec (Code)
open D5.S0.Rewriting
open TypedSK (Ty)
open TypedSKCodec (contextTokens encodeResult putTokens)
open TypedSKGoalCodec (encode)
open TypedSKValueCodec (bitCode)
open P4PositiveEndpoint (assemble contextWidth context_width fastBoth)
open private Scalar.code Scalar.correct comp_eval pair_eval left_eval right_eval fst
  from D5.S0.Rewriting.TypedSKRunCode
open private guarded_value from FastGoalHalving

/-- Take the declared length of the context frame constructed by the existing bounded reader. -/
def widthCode : Code := .comp .left FastContextJoin.context

theorem width_same_on_goals (Γ : List Ty) (a : Ty)
    (width : (encode Γ a).unpair.1 ≤ 80)
    (fields : ∀ t ∈ a :: Γ, (encodeResult (.accepted t)).length ≤ 20) :
    widthCode.eval (encode Γ a) = (Scalar.code contextWidth).eval (encode Γ a) := by
  simp only [widthCode, comp_eval, FastContextJoin.context_exact Γ a width fields,
    Part.bind_some, left_eval, bitCode, Nat.unpair_pair, Scalar.correct, context_width]

theorem width_rejects_window_or_numeral (n : Nat)
    (invalid : 80 < n.unpair.1 ∨ 2 ^ n.unpair.1 ≤ n.unpair.2) :
    widthCode.eval n = Part.some 0 := by
  simp only [widthCode, FastContextJoin.context, comp_eval, pair_eval, left_eval,
    P4BoundedOrderedFields.rejects_window_or_numeral n invalid, Part.bind_some, Part.map_some,
    Scalar.correct, guarded_value, fst, Nat.unpair_pair, ite_true, Nat.unpair_zero]
  rfl

/-- Apply the bounded width substitution at the original pair position. -/
def upgraded : Code :=
  .comp (Scalar.code assemble)
    (.pair (.pair .left (.comp widthCode .left)) (.pair .right (.comp fastBoth .right)))

theorem upgraded_same_on_goals (Γ : List Ty) (a : Ty) (frame : Nat)
    (width : (encode Γ a).unpair.1 ≤ 80)
    (fields : ∀ t ∈ a :: Γ, (encodeResult (.accepted t)).length ≤ 20) :
    upgraded.eval (Nat.pair (encode Γ a) frame) =
      P4PositiveEndpoint.upgraded.eval (Nat.pair (encode Γ a) frame) := by
  simp only [upgraded, P4PositiveEndpoint.upgraded, comp_eval, pair_eval, left_eval, right_eval,
    Nat.unpair_pair, Part.bind_some, width_same_on_goals Γ a width fields]

theorem fixed_width : widthCode.eval P4PreparedEliminationRoot.raw = Part.some 38 := by
  open P4PreparedEliminationRoot (Γ A B C raw_request) in
  have fields : ∀ t ∈ A :: Γ, (encodeResult (.accepted t)).length ≤ 20 := by
    intro t ht
    simp only [Γ, List.mem_cons, List.not_mem_nil, or_false] at ht
    rcases ht with rfl | rfl | rfl <;> decide +kernel
  have actualWidth : (putTokens (contextTokens Γ)).length = 38 := by decide +kernel
  rw [← raw_request, width_same_on_goals Γ A (by decide +kernel) fields,
    Scalar.correct, context_width, actualWidth]

#print axioms width_same_on_goals
#print axioms width_rejects_window_or_numeral
#print axioms upgraded_same_on_goals
#print axioms fixed_width

end Roadmap45.ContextWidthRepair
