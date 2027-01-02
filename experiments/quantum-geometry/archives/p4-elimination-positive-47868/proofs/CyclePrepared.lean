import WideFrame

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CyclePrepared

open Nat.Partrec (Code)
open TypedSK (Ty)
open P4NegativeConeCode (pack pushCode push_value conePlan cone_plan_value)
open private Scalar Scalar.code Scalar.value Scalar.correct comp pair fst snd lit
  from D5.S0.Rewriting.TypedSKRunCode
open private width marks rootField from NegativeModelEndpoint
open private cons from TypeFieldSequence

/-- Build the ordered formula plan one cell at a time, with a fixed maximum
determined by the program. The input formula cells are read directly. -/
def first : Nat → Scalar
  | 0 => lit 0
  | k+1 => comp pushCode (pair (comp fst snd) (comp (first k) (comp snd snd)))

theorem first_value (u : List Ty) :
    Scalar.value (first u.length) (TypeFieldSequence.pack u) = pack (u.map TypeFieldAST.ast) := by
  induction u with
  | nil => rfl
  | cons a us ih =>
    simp only [List.length_cons, first, TypeFieldSequence.pack, cons, comp, pair, fst, snd, Nat.unpair_pair,
      ih, push_value, List.map_cons, pack.eq_2]

/-- Same input as P4StreamingBody's inherited plan, on the four-formula domain. -/
def planFour : Scalar :=
  pair (pair (pair width marks) (comp (first 4) fst))
    (comp P4StreamRows.reverseStack (comp conePlan (pair width rootField)))

theorem plan_four (u : List Ty) (root bitmap : Nat)
    (four : u.length = 4) (bound : root < 2^u.length) :
    Scalar.value planFour (Nat.pair (TypeFieldSequence.pack u) (P4ModelObservation.packet u.length root bitmap)) =
      Nat.pair (Nat.pair (Nat.pair u.length bitmap) (pack (u.map TypeFieldAST.ast)))
        (pack (P4ConeModel.coneMasks u.length root)) := by
  simp only [planFour, comp, pair, fst, snd, width, marks, rootField, P4ModelObservation.packet,
    Nat.unpair_pair, cone_plan_value _ _ bound, P4StreamRows.reverse_value, List.reverse_reverse]
  rw [← four, first_value]

#print axioms plan_four
end D5.S0.Rewriting.P4CyclePrepared
