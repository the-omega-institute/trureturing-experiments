import EvalLaws
import ProofTermFrames
import GoalFrameSequenceFast
import Batteries.Tactic.OpenPrivate
set_option autoImplicit false
namespace D5.S0.Rewriting.P4PositiveEndpoint
open Nat.Partrec (Code)
open TypedSK (Ty Term)
open TypedSKCodec (Bits putTokens contextTokens tyTokens termTokens encodeInput encodeResult)
open TypedSKValueCodec (bitCode)
open Lax51Proofs.RamToTM (bitsValue)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd inc comp pair
  repeatStep dispatch dispatch_value sub sub_value
  from D5.S0.Rewriting.TypedSKRunCode
open private cat cat_exact appendToken append_exact from ProofTermFrames
open private packets_append from TypeFieldAST
open private typePayload push pack_ne_zero from GoalFrameSequenceFast
open private contextFields typeField rest_lt_field from D5.S0.Rewriting.TypedSKGoalCodec

private def pile (Γ : List Ty) : Nat := GoalFrameSequenceFast.pack (Γ.map typePayload)
private def pop : Scalar := comp P4PairPredecessor.fast fst
private def typeBits : Scalar :=
  let raw := comp fst pop
  pair (sub (comp fst raw) (lit 1)) (comp fst (comp P4PairHalf.halve (comp snd raw)))
private def addAssumption : Scalar :=
  comp (appendToken .addAssumption) (comp cat (pair snd typeBits))
private def stepContext : Scalar :=
  dispatch (comp snd pop) arg (pair (comp snd pop) addAssumption)

private theorem extend (rest : List Bits) (a : Ty) (ts : List TypedSKCodec.Token)
    (nonempty : GoalFrameSequenceFast.pack rest ≠ 0) :
    Scalar.value stepContext (Nat.pair (GoalFrameSequenceFast.pack (rest ++ [typePayload a]))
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
  simp only [stepContext, dispatch_value, pair, comp, snd, Nat.unpair_pair, grown, popped,
    show stack ≠ 0 from nonempty, ite_false, addAssumption, val, cat_exact, ← packets_append,
    append_exact, stack]

private theorem traverse (goal : Ty) (Γ tail : List Ty) (fuel : Nat) (enough : Γ.length ≤ fuel) :
    ((Scalar.value stepContext)^[fuel])
      (Nat.pair (pile (goal :: Γ)) (bitCode (putTokens (contextTokens tail)))) =
      Nat.pair (pile [goal]) (bitCode (putTokens (contextTokens (Γ ++ tail)))) := by
  induction Γ using List.reverseRecOn generalizing tail fuel with
  | nil =>
    rw [List.nil_append]
    apply Function.iterate_fixed
    simp only [stepContext, dispatch_value, fst, snd, Nat.unpair_pair, comp, pop, pile,
      List.map_cons,List.map_nil, GoalFrameSequenceFast.pack, List.foldl_cons, List.foldl_nil, push,
      P4PairPredecessor.fast_value, Nat.add_sub_cancel, ite_true, arg, id_eq]
  | append_singleton rest a ih =>
    cases fuel with
    | zero => simp at enough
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
        extend _ _ _ nonempty, ← contextTokens.eq_2]
      exact ih (a::tail) fuel (by simpa using enough)

private def build : Scalar :=
  let start := pair fst (lit (bitCode (putTokens (contextTokens []))))
  comp snd (comp (repeatStep stepContext) (pair start snd))

def contextFrame : Code :=
  .comp (Scalar.code build) (.pair GoalFrameSequenceFast.reader .left)

theorem context_frame (Γ : List Ty) (a : Ty) :
    contextFrame.eval (TypedSKGoalCodec.encode Γ a) =
      Part.some (bitCode (putTokens (contextTokens Γ))) := by
  have room : (a :: Γ).length ≤ (TypedSKGoalCodec.encode Γ a).unpair.1 := by
        have lower : Γ.length ≤ (contextFields Γ).length := by
          induction Γ with
          | nil => exact Nat.zero_le _
          | cons b Γ ih =>
            exact Nat.succ_le_of_lt (ih.trans_lt (rest_lt_field (encodeResult (.accepted b)) (contextFields Γ)))
        simp only [TypedSKGoalCodec.encode, bitCode, Nat.unpair_pair, List.length_cons, typeField]
        exact Nat.succ_le_of_lt (lower.trans_lt (rest_lt_field (encodeResult (.accepted a)) (contextFields Γ)))
  rw [contextFrame, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, GoalFrameSequenceFast.reader_goal, Roadmap45.EvalLaws.firstProjection,
    Part.bind_some, Part.map_some, Part.bind_some, Scalar.correct]
  simp only [build, comp, pair, repeatStep, lit, fst, snd, Nat.unpair_pair]
  change Part.some (((Scalar.value stepContext)^[((TypedSKGoalCodec.encode Γ a).unpair.1)])
    (Nat.pair (pile (a :: Γ)) (bitCode (putTokens (contextTokens []))))).unpair.2 = _
  rw [traverse _ _ _ _ ((Nat.le_succ Γ.length).trans room), Nat.unpair_pair, List.append_nil]

#print axioms context_frame
end D5.S0.Rewriting.P4PositiveEndpoint
