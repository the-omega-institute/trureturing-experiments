import Join
import BoundedOrderedFields
import FastGoalHalving

set_option autoImplicit false

namespace Roadmap45.BoundedContextJoin

open Nat.Partrec (Code)
open D5.S0.Rewriting
open TypedSK (Ty Term)
open TypedSKCodec (putTokens termTokens contextTokens encodeInput encodeResult)
open TypedSKGoalCodec (encode)
open TypedSKValueCodec (bitCode)
open P4PositiveEndpoint (contextFrame attach)
open private Scalar Scalar.code Scalar.value Scalar.correct fst guarded
  comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode
open private build from Context
open private cat cat_exact from ProofTermFrames
open private packets_append from TypeFieldAST
open private typePayload pack_ne_zero from GoalFrameSequenceFast
open private guarded_value from FastGoalHalving

/-- Use the already verified faster reader, and propagate failure before joining
the ordered context to the same term payload. -/
def context : Code :=
  .comp (Scalar.code (guarded fst build)) (.pair P4BoundedOrderedFields.reader .left)

def join : Code :=
  .comp (Scalar.code (guarded fst cat)) (.pair (.comp context .left) .right)

theorem context_exact (Γ : List Ty) (goal : Ty)
    (width : (encode Γ goal).unpair.1 ≤ 80)
    (payloads : ∀ a ∈ goal :: Γ, (encodeResult (.accepted a)).length ≤ 20) :
    context.eval (encode Γ goal) = contextFrame.eval (encode Γ goal) := by
  have nonempty : GoalFrameSequenceFast.pack ((goal :: Γ).map typePayload) ≠ 0 := by
    cases Γ using List.reverseRecOn with
    | nil => exact pack_ne_zero [] _
    | append_singleton rest last =>
      rw [← List.cons_append, List.map_append, List.map_singleton]
      exact pack_ne_zero _ _
  change GoalFrameSequenceFast.pack ((goal :: Γ).map (fun a => encodeResult (.accepted a))) ≠ 0 at nonempty
  simp only [context, contextFrame, comp_eval, pair_eval,
    P4BoundedOrderedFields.reader_same_on_goals Γ goal width payloads, GoalFrameSequenceFast.reader_goal,
    left_eval, Part.bind_some, Part.map_some, Scalar.correct, guarded_value, fst, Nat.unpair_pair,
    nonempty, ite_false]

theorem exact_join (Γ : List Ty) (goal : Ty) (t : Term)
    (width : (encode Γ goal).unpair.1 ≤ 80)
    (payloads : ∀ a ∈ goal :: Γ, (encodeResult (.accepted a)).length ≤ 20) :
    join.eval (Nat.pair (encode Γ goal) (bitCode (putTokens (termTokens t)))) =
      Part.some (bitCode (encodeInput Γ t)) := by
  have nonzero : bitCode (putTokens (contextTokens Γ)) ≠ 0 := by
    have positive : 0 < (putTokens (contextTokens Γ)).length := by
      cases Γ <;> simp [contextTokens, putTokens, packets_append, TypedSKCodec.putToken]
    intro eq
    have both := congrArg (fun n : Nat => n.unpair.1) eq
    simp only [bitCode, Nat.unpair_pair] at both
    exact (Nat.ne_of_gt positive) (both.trans (show (Nat.unpair 0).1 = 0 from rfl))
  simp only [join, comp_eval, pair_eval, left_eval, right_eval, Nat.unpair_pair,
    context_exact Γ goal width payloads, P4PositiveEndpoint.context_frame, Part.bind_some,
    Part.map_some, Scalar.correct, guarded_value, fst, nonzero, ite_false, cat_exact, ← packets_append, encodeInput]

theorem rejects_missing_context (raw termBits : Nat)
    (missing : P4BoundedOrderedFields.reader.eval raw = Part.some 0) :
    join.eval (Nat.pair raw termBits) = Part.some 0 := by
  have noContext : context.eval raw = Part.some 0 := by
    simp [context, comp_eval, pair_eval, missing, left_eval, Scalar.correct, guarded_value, fst]
  simp [join, comp_eval, pair_eval, left_eval, right_eval, noContext, Scalar.correct, guarded_value, fst]

#print axioms context_exact
#print axioms exact_join
#print axioms rejects_missing_context

end Roadmap45.BoundedContextJoin
