import PreparedPositiveHandoff
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.ClaimRepair

open Nat.Partrec (Code)
open D5.S0.Rewriting
open TypedSK (Ty)
open TypedSKCodec (contextTokens encodeResult putTokens)
open TypedSKGoalCodec (encode)
open TypedSKValueCodec (bitCode)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd lit comp pair arg
  repeatStep guarded dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private guarded_value from FastGoalHalving
open private equalFlag equalFlag_value from PairBoundaryCode
open private typePayload push pack_ne_zero from GoalFrameSequenceFast
open private pop pile from Context
open private context_fields_length stepFast traverse_fast from FastContextJoin
open private contextFields typeField rest_lt_field from D5.S0.Rewriting.TypedSKGoalCodec
open private candidate from BoundedOrderedFields
open private nextField next_exact width from Prefix
open private inputKey check testClaim testNormal emit from Wire

private def residual : Scalar :=
  let start := pair fst (lit (bitCode (putTokens (contextTokens []))))
  comp (repeatStep stepFast) (pair start snd)

/-- Preserve the reader's zero sentinel and project the sole remaining goal field. -/
private def expected : Scalar :=
  comp (guarded fst (comp (pair (lit 5) (comp fst pop)) residual)) (pair candidate fst)

def claimFrame : Code := Scalar.code expected

theorem claimFrame_exact (Γ : List Ty) (a : Ty)
    (window : (encode Γ a).unpair.1 ≤ 80)
    (fields : ∀ t ∈ a :: Γ, (encodeResult (.accepted t)).length ≤ 20) :
    claimFrame.eval (encode Γ a) = Part.some (Nat.pair 5 (bitCode (encodeResult (.accepted a)))) := by
  have room : Γ.length ≤ (encode Γ a).unpair.1 := by
    have lower := context_fields_length Γ
    simp only [encode, bitCode, Nat.unpair_pair, typeField]
    exact Nat.le_of_lt (lower.trans_lt (rest_lt_field (encodeResult (.accepted a)) (contextFields Γ)))
  have nonempty : pile (a :: Γ) ≠ 0 := by
    unfold pile
    cases Γ using List.reverseRecOn with
    | nil => exact pack_ne_zero [] _
    | append_singleton rest last =>
      rw [← List.cons_append, List.map_append, List.map_singleton]
      exact pack_ne_zero _ _
  have parsed := (P4BoundedOrderedFields.reader_same_on_goals Γ a window fields).trans
    (GoalFrameSequenceFast.reader_goal Γ a)
  have stack : Scalar.value candidate (encode Γ a) = pile (a :: Γ) :=
    Part.some_inj.mp ((Scalar.correct candidate _).symm.trans parsed)
  rw [claimFrame, Scalar.correct]
  simp only [expected, comp, pair, guarded_value, fst,
    Nat.unpair_pair, stack, nonempty, ite_false, residual, lit, repeatStep, snd]
  rw [traverse_fast a Γ [] _ room]
  simp only [pop, comp, fst, Nat.unpair_pair, pile, List.map_cons, List.map_nil,
    GoalFrameSequenceFast.pack, List.foldl_cons, List.foldl_nil, push,
    P4PairPredecessor.fast_value, Nat.add_sub_cancel, typePayload]

theorem claimFrame_rejects (n : Nat)
    (rejected : P4BoundedOrderedFields.reader.eval n = Part.some 0) :
    claimFrame.eval n = Part.some 0 := by
  have zero : Scalar.value candidate n = 0 :=
    Part.some_inj.mp ((Scalar.correct candidate _).symm.trans rejected)
  rw [claimFrame, Scalar.correct]
  simp only [expected, comp, pair, guarded_value, fst,
    zero, Nat.unpair_pair, ite_true]

private def testClaimFast : Scalar :=
  comp (guarded fst equalFlag) (pair (comp expected inputKey) (comp snd check))

/-- The new expected goal feeds the original claim slot, before normalization and emission. -/
def claimAssembler : Code :=
  Scalar.code (dispatch testClaimFast (lit 0) (dispatch testNormal (lit 0) emit))

theorem assemble_same_on_goals (Γ : List Ty) (a : Ty) (h s rs : Nat)
    (window : (encode Γ a).unpair.1 ≤ 80)
    (fields : ∀ t ∈ a :: Γ, (encodeResult (.accepted t)).length ≤ 20) :
    claimAssembler.eval (P4PositiveEndpoint.packet (encode Γ a) h s rs) =
      (Scalar.code P4PositiveEndpoint.assemble).eval
        (P4PositiveEndpoint.packet (encode Γ a) h s rs) := by
  let wanted := Nat.pair 5 (bitCode (encodeResult (.accepted a)))
  have found : Scalar.value expected (encode Γ a) = wanted :=
    Part.some_inj.mp ((Scalar.correct expected _).symm.trans (claimFrame_exact Γ a window fields))
  have positive : (0 : Nat) ≠ Nat.pair 5 (bitCode (encodeResult (.accepted a))) := by
    intro eq
    have tag := congrArg (fun n : Nat => n.unpair.1) eq
    simp [Nat.unpair_pair, Nat.unpair_zero] at tag
  have test_eq :
      Scalar.value testClaimFast (P4PositiveEndpoint.packet (encode Γ a) h s rs) =
        Scalar.value testClaim (P4PositiveEndpoint.packet (encode Γ a) h s rs) := by
    simp only [testClaimFast, testClaim, P4PositiveEndpoint.packet, inputKey, comp, pair,
      guarded_value, fst, snd, Nat.unpair_pair, found, positive, lit, next_exact,
      ite_false, equalFlag_value, wanted, eq_comm]
  simp only [claimAssembler, P4PositiveEndpoint.assemble, Scalar.correct, dispatch_value, test_eq]

theorem wrong_checker_result (Γ : List Ty) (a : Ty) (s f c other : Nat)
    (window : (encode Γ a).unpair.1 ≤ 80)
    (fields : ∀ t ∈ a :: Γ, (encodeResult (.accepted t)).length ≤ 20)
    (wrong : c ≠ Nat.pair 5 (bitCode (encodeResult (.accepted a)))) :
    claimAssembler.eval
      (P4PositiveEndpoint.packet (encode Γ a) (width Γ) s (Nat.pair (Nat.pair f c) other)) =
      Part.some 0 := by
  rw [assemble_same_on_goals Γ a _ _ _ window fields, Scalar.correct,
    P4PositiveEndpoint.bad_claim Γ a s c f other wrong]

theorem wrong_checker_goal (Γ : List Ty) (a b : Ty) (s f other : Nat)
    (window : (encode Γ a).unpair.1 ≤ 80)
    (fields : ∀ t ∈ a :: Γ, (encodeResult (.accepted t)).length ≤ 20) (wrong : b ≠ a) :
    claimAssembler.eval (P4PositiveEndpoint.packet (encode Γ a) (width Γ) s
      (Nat.pair (Nat.pair f (Nat.pair 5 (bitCode (encodeResult (.accepted b))))) other)) =
      Part.some 0 := by
  apply wrong_checker_result Γ a s f _ other window fields
  intro eq
  have codeEq := congrArg (fun n : Nat => n.unpair.2) eq
  simp only [Nat.unpair_pair] at codeEq
  have bitsEq : encodeResult (.accepted b) = encodeResult (.accepted a) :=
    Option.some.inj (((TypedSKValueCodec.bitDecode_exact _ _).mpr rfl).symm.trans
      (codeEq ▸ (TypedSKValueCodec.bitDecode_exact _ _).mpr rfl))
  have resultEq := congrArg TypedSKCodec.decodeResult bitsEq
  simp only [TypedSKCodec.decodeResult_encodeResult, Option.some.injEq,
    TypedSKCodec.Result.accepted.injEq] at resultEq
  exact wrong resultEq


theorem wrong_normalizer_tag (Γ : List Ty) (a : Ty) (s f e tag payload : Nat)
    (window : (encode Γ a).unpair.1 ≤ 80)
    (fields : ∀ t ∈ a :: Γ, (encodeResult (.accepted t)).length ≤ 20) (wrong : tag ≠ 5) :
    claimAssembler.eval (P4PositiveEndpoint.packet (encode Γ a) (width Γ) s
      (Nat.pair (Nat.pair f (Nat.pair 5 (bitCode (encodeResult (.accepted a)))))
        (Nat.pair e (Nat.pair tag payload)))) = Part.some 0 := by
  rw [assemble_same_on_goals Γ a _ _ _ window fields, Scalar.correct,
    P4PositiveEndpoint.bad_normal Γ a s f e tag payload wrong]

theorem fixed_claim : claimFrame.eval P4PreparedEliminationRoot.raw = Part.some 966 := by
  open P4PreparedEliminationRoot (A B C Γ raw_request) in
  have fields : ∀ t ∈ A :: Γ, (encodeResult (.accepted t)).length ≤ 20 := by
    intro t ht
    simp only [Γ, List.mem_cons, List.not_mem_nil, or_false] at ht
    rcases ht with rfl | rfl | rfl <;> decide +kernel
  rw [← raw_request, claimFrame_exact Γ A (by decide +kernel) fields]
  have frame : Nat.pair 5 (bitCode (encodeResult (.accepted A))) = 966 := by decide +kernel
  rw [frame]

#print axioms claimFrame_exact
#print axioms claimFrame_rejects
#print axioms assemble_same_on_goals
#print axioms wrong_checker_result
#print axioms wrong_checker_goal
#print axioms wrong_normalizer_tag
#print axioms fixed_claim

end Roadmap45.ClaimRepair
