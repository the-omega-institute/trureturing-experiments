import BoundedContextJoin
import BinaryFrameAppend

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.FastContextJoin

open Nat.Partrec (Code)
open D5.S0.Rewriting
open TypedSK (Ty Term)
open TypedSKCodec (Bits Token putTokens termTokens tyTokens contextTokens encodeInput encodeResult)
open TypedSKGoalCodec (encode)
open TypedSKValueCodec (bitCode)
open Lax51Proofs.RamToTM (bitsValue)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd comp pair
  repeatStep dispatch dispatch_value sub sub_value comp_eval pair_eval left_eval right_eval
  add add_value guarded from D5.S0.Rewriting.TypedSKRunCode
open private comp_value from CheckedCompact
open private pair_value from AbstractWalk
open private lessFlag lessFlag_value from PairBoundaryCode
open private guarded_value from FastGoalHalving
open private cat cat_exact from ProofTermFrames
open private numericalCat from BinaryFrameAppend
open private packets_append from TypeFieldAST
open private typePayload push pack_ne_zero from GoalFrameSequenceFast
open private contextFields typeField rest_lt_field from D5.S0.Rewriting.TypedSKGoalCodec
open private pop typeBits pile from Context

/-- Keep the old operation for frames outside the checked binary window. -/
private def catFast : Scalar :=
  let size := add (comp fst fst) (comp fst snd)
  dispatch (comp lessFlag (pair size (lit 65))) cat (numericalCat 6)

private theorem cat_fast_exact (a b : Bits) :
    Scalar.value catFast (Nat.pair (bitCode a) (bitCode b)) = bitCode (a ++ b) := by
  by_cases fit : (a ++ b).length < 65
  · have new := BinaryFrameAppend.append_exact 6 a b (by simpa using Nat.le_of_lt_succ fit)
    rw [BinaryFrameAppend.append, Scalar.correct, Part.some_inj] at new
    simpa only [catFast, dispatch_value, comp_value, pair_value, lessFlag_value, add_value,
      lit, fst, snd, bitCode, Nat.unpair_pair, ← List.length_append, fit, ite_true, one_ne_zero,
      ite_false] using new
  · have prior := cat_exact a b
    simpa only [catFast, dispatch_value, comp_value, pair_value, lessFlag_value, add_value,
      lit, fst, snd, bitCode, Nat.unpair_pair, ← List.length_append, fit, ite_false, ite_true] using prior

private def appendFast (t : Token) : Scalar :=
  comp catFast (pair arg (lit (bitCode (putTokens [t]))))

private theorem append_fast_exact (ts : List Token) (t : Token) :
    Scalar.value (appendFast t) (bitCode (putTokens ts)) = bitCode (putTokens (ts ++ [t])) := by
  simp only [appendFast, comp_value, pair_value, arg, id_eq, lit, cat_fast_exact, packets_append]

private def addFast : Scalar := comp (appendFast .addAssumption) (comp catFast (pair snd typeBits))
private def stepFast : Scalar := dispatch (comp snd pop) arg (pair (comp snd pop) addFast)

private theorem extend_fast (rest : List Bits) (a : Ty) (ts : List Token)
    (nonempty : GoalFrameSequenceFast.pack rest ≠ 0) :
    Scalar.value stepFast (Nat.pair (GoalFrameSequenceFast.pack (rest ++ [typePayload a]))
      (bitCode (putTokens ts))) =
      Nat.pair (GoalFrameSequenceFast.pack rest)
        (bitCode (putTokens (ts ++ tyTokens a ++ [.addAssumption]))) := by
  let stack := GoalFrameSequenceFast.pack rest
  have grown : GoalFrameSequenceFast.pack (rest ++ [typePayload a]) =
      Nat.pair (bitCode (typePayload a)) stack + 1 := GoalFrameSequenceFast.pack_snoc _ _
  have val : Scalar.value typeBits (Nat.pair (Nat.pair (bitCode (typePayload a)) stack + 1)
      (bitCode (putTokens ts))) = bitCode (putTokens (tyTokens a)) := by
    simp only [typeBits, pop, comp, pair, fst, snd, sub_value, lit, Nat.unpair_pair,
      P4PairPredecessor.fast_value, P4PairHalf.halve_value, Nat.add_sub_cancel, typePayload,
      encodeResult, bitCode, List.length_cons, bitsValue, Nat.bit_val, Bool.toNat_true]
    congr 1
    omega
  have popped : Scalar.value pop (Nat.pair (Nat.pair (bitCode (typePayload a)) stack + 1)
      (bitCode (putTokens ts))) = Nat.pair (bitCode (typePayload a)) stack := by
    simp only [pop, comp, fst, Nat.unpair_pair, P4PairPredecessor.fast_value, Nat.add_sub_cancel]
  simp only [stepFast, dispatch_value, pair, comp, snd, Nat.unpair_pair, grown, popped,
    show stack ≠ 0 from nonempty, ite_false, addFast, val, cat_fast_exact, ← packets_append,
    append_fast_exact, stack]

private theorem traverse_fast (goal : Ty) (Γ tail : List Ty) (fuel : Nat) (room : Γ.length ≤ fuel) :
    ((Scalar.value stepFast)^[fuel])
      (Nat.pair (pile (goal :: Γ)) (bitCode (putTokens (contextTokens tail)))) =
      Nat.pair (pile [goal]) (bitCode (putTokens (contextTokens (Γ ++ tail)))) := by
  induction Γ using List.reverseRecOn generalizing tail fuel with
  | nil =>
    rw [List.nil_append]
    apply Function.iterate_fixed
    simp only [stepFast, dispatch_value, fst, snd, Nat.unpair_pair, comp, pop, pile,
      List.map_cons, List.map_nil, GoalFrameSequenceFast.pack, List.foldl_cons, List.foldl_nil, push,
      P4PairPredecessor.fast_value, Nat.add_sub_cancel, ite_true, arg, id_eq]
  | append_singleton rest a ih =>
    cases fuel with
    | zero => simp at room
    | succ fuel =>
      have nonempty : pile (goal :: rest) ≠ 0 := by
        unfold pile
        cases rest using List.reverseRecOn with
        | nil => exact pack_ne_zero [] (typePayload goal)
        | append_singleton xs x =>
          rw [← List.cons_append, List.map_append]
          exact pack_ne_zero _ _
      rw [Function.iterate_succ_apply, List.append_assoc, List.singleton_append]
      rw [show pile (goal :: (rest ++ [a])) = GoalFrameSequenceFast.pack
          ((goal :: rest).map typePayload ++ [typePayload a]) by simp [pile],
        extend_fast _ _ _ nonempty, ← contextTokens.eq_2]
      exact ih (a::tail) fuel (by simpa using room)

private def buildFast : Scalar :=
  let start := pair fst (lit (bitCode (putTokens (contextTokens []))))
  comp snd (comp (repeatStep stepFast) (pair start snd))

def context : Code :=
  .comp (Scalar.code (guarded fst buildFast)) (.pair P4BoundedOrderedFields.reader .left)

def join : Code :=
  .comp (Scalar.code (guarded fst catFast)) (.pair (.comp context .left) .right)

private theorem context_fields_length (Γ : List Ty) : Γ.length ≤ (contextFields Γ).length := by
  induction Γ with
  | nil => exact Nat.zero_le _
  | cons b Γ ih =>
    exact Nat.succ_le_of_lt (ih.trans_lt (rest_lt_field (encodeResult (.accepted b)) (contextFields Γ)))

theorem context_exact (Γ : List Ty) (goal : Ty)
    (width : (encode Γ goal).unpair.1 ≤ 80)
    (payloads : ∀ a ∈ goal :: Γ, (encodeResult (.accepted a)).length ≤ 20) :
    context.eval (encode Γ goal) = Part.some (bitCode (putTokens (contextTokens Γ))) := by
  have room : Γ.length ≤ (encode Γ goal).unpair.1 := by
    have lower := context_fields_length Γ
    simp only [encode, bitCode, Nat.unpair_pair, typeField]
    exact Nat.le_of_lt (lower.trans_lt (rest_lt_field (encodeResult (.accepted goal)) (contextFields Γ)))
  have nonempty : pile (goal :: Γ) ≠ 0 := by
    unfold pile
    cases Γ using List.reverseRecOn with
    | nil => exact pack_ne_zero [] _
    | append_singleton rest last =>
      rw [← List.cons_append, List.map_append, List.map_singleton]
      exact pack_ne_zero _ _
  simp only [context, comp_eval, pair_eval, P4BoundedOrderedFields.reader_same_on_goals _ _ width payloads,
    GoalFrameSequenceFast.reader_goal, left_eval, Part.bind_some, Part.map_some, Scalar.correct]
  change Part.some (Scalar.value (guarded fst buildFast)
    (Nat.pair (pile (goal :: Γ)) (encode Γ goal).unpair.1)) = _
  simp only [guarded_value, fst, Nat.unpair_pair, nonempty, ite_false,
    buildFast, comp, pair, repeatStep, lit, snd]
  rw [traverse_fast _ _ _ _ room, Nat.unpair_pair, List.append_nil]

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
    context_exact Γ goal width payloads, Part.bind_some, Part.map_some, Scalar.correct,
    guarded_value, fst, nonzero, ite_false, cat_fast_exact, ← packets_append, encodeInput]

#print axioms cat_fast_exact
#print axioms exact_join

end Roadmap45.FastContextJoin
