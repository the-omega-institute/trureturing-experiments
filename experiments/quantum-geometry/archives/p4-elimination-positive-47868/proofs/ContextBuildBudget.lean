import ContextInsert
import Batteries.Tactic.OpenPrivate
set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ContextBuild
open D5.S0.Rewriting
open P4Radix.LoadCheck
open IndexedWindow.Bounded (enough big dispatchWide)
open TypedSKCodec (Token Bits putTokens tyTokens encodeResult contextTokens)
open TypedSKValueCodec (bitCode)
open TypedSK (Ty)
open P4PreparedEliminationRoot (A Γ C raw)
open Roadmap45.PositiveFrontCapacity (orderedStack contextBuildInput contextFrame widthAfterReaderAndBuild)
open private Scalar Scalar.code Scalar.value arg lit fst snd comp pair repeatStep dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private comp_value from CheckedCompact
open private pair_value from AbstractWalk
open private packets_append from TypeFieldAST
open private pop pile from Context
open private stepFast addFast appendFast append_fast_exact catFast cat_fast_exact buildFast extend_fast
  from FastContextJoin
open private typePayload from GoalFrameSequenceFast
open private popHit popValue budgetOK typeValue insertHit from ContextInsert
open private frameSize from ContextAppend
local notation "budget" => (2^4095 : Nat)
local notation "ceiling" => GuardBounds.cap

private theorem stepEntry (stk v : Nat) (fit : B 128 stk) (other : B 128 v) :
    Hit budget (comp snd pop) (Nat.pair stk v) ∧
    Scalar.value (comp snd pop) (Nat.pair stk v) = (stk-1).unpair.2 ∧ B 128 ((stk-1).unpair.2) := by
  have p := popHit stk v fit other
  have small : B 128 (stk-1) := (Nat.sub_le _ _).trans_lt fit
  refine ⟨chain p (s ?_), ?_, rightB small⟩
  · rw [popValue]
    exact grow small (by decide : 128 ≤ 4095)
  · simp only [comp, snd, popValue]

private theorem addValue (t : Ty) (tail : Nat) (ts : List Token) :
    Scalar.value addFast (Nat.pair (Nat.pair (bitCode (typePayload t)) tail + 1)
        (bitCode (putTokens ts))) = bitCode (putTokens (ts ++ tyTokens t ++ [.addAssumption])) := by
  rw [addFast, comp_value, comp_value, pair_value, typeValue]
  rw [show Scalar.value snd (Nat.pair (Nat.pair (bitCode (typePayload t)) tail + 1)
    (bitCode (putTokens ts))) = bitCode (putTokens ts) by simp only [snd, Nat.unpair_pair]]
  rw [cat_fast_exact, ← packets_append, append_fast_exact]

private theorem stepOn (t : Ty) (tail : Nat) (ts : List Token)
    (fit : B 128 (Nat.pair (bitCode (typePayload t)) tail + 1))
    (width : (bitCode (typePayload t)).unpair.1 ≤ 64)
    (small : (bitCode (typePayload t)).unpair.2 < 2^20)
    (h : (putTokens (ts ++ tyTokens t ++ [.addAssumption])).length ≤ 64)
    (live : tail ≠ 0) :
    Hit budget stepFast (Nat.pair (Nat.pair (bitCode (typePayload t)) tail + 1)
      (bitCode (putTokens ts))) := by
  have other := frameSize (putTokens ts) (by rw [packets_append, packets_append] at h
                                             simp only [List.length_append] at h; omega)
  have b := bound fit other
  obtain ⟨p,eq,room⟩ := stepEntry _ _ fit other
  rw [Nat.add_sub_cancel, Nat.unpair_pair] at eq room
  have make := insertHit t tail ts fit width small h
  rw [stepFast]
  apply dispatchWide budgetOK (grow b (by decide)) p (by rw [eq]; exact grow room (by decide))
  · intro zero
    rw [eq] at zero
    exact (live zero).elim
  · intro _
    refine ⟨both p make, ?_⟩
    rw [pair_value, eq, addValue]
    exact grow (bound room (frameSize _ h)) (by decide)

private theorem stepOff (stk v : Nat) (fit : B 128 stk) (other : B 128 v)
    (empty : (stk-1).unpair.2 = 0) : Hit budget stepFast (Nat.pair stk v) := by
  have b := bound fit other
  obtain ⟨p,eq,room⟩ := stepEntry _ _ fit other
  rw [stepFast]
  apply dispatchWide budgetOK (grow b (by decide)) p (by rw [eq]; exact grow room (by decide))
  · intro _
    refine ⟨idHit (big budgetOK (grow b (by decide))), ?_⟩
    simp only [arg, id_eq]
    exact grow b (by decide)
  · intro nonzero
    rw [eq] at nonzero
    exact (nonzero empty).elim

private def initial := Nat.pair orderedStack (bitCode (putTokens (contextTokens [])))
private def middle := Nat.pair (pile [A,P4PreparedEliminationRoot.B])
  (bitCode (putTokens (contextTokens [C])))
private def final := Nat.pair (pile [A]) contextFrame

private theorem first : Hit budget stepFast initial := by
  have shape : initial = Nat.pair (Nat.pair (bitCode (typePayload C))
      (pile [A,P4PreparedEliminationRoot.B]) + 1) (bitCode (putTokens (contextTokens []))) := by
    decide +kernel
  rw [shape]
  exact stepOn C _ _ (by unfold B; decide +kernel) (by decide +kernel) (by decide +kernel)
    (by decide +kernel) (by decide +kernel)

private theorem second : Hit budget stepFast middle := by
  have shape : middle = Nat.pair (Nat.pair (bitCode (typePayload P4PreparedEliminationRoot.B))
      (pile [A]) + 1) (bitCode (putTokens (contextTokens [C]))) := by decide +kernel
  rw [shape]
  exact stepOn P4PreparedEliminationRoot.B _ _ (by unfold B; decide +kernel) (by decide +kernel)
    (by decide +kernel) (by decide +kernel) (by decide +kernel)

private theorem stationary : Hit budget stepFast final :=
  stepOff _ _ (by unfold B; decide +kernel) (by unfold B; decide +kernel) (by decide +kernel)

private theorem stepValue (t : Ty) (tail : Nat) (ts : List Token) (ok : tail ≠ 0) :
    Scalar.value stepFast (Nat.pair (Nat.pair (bitCode (typePayload t)) tail + 1)
      (bitCode (putTokens ts))) =
      Nat.pair tail (bitCode (putTokens (ts ++ tyTokens t ++ [.addAssumption]))) := by
  let x := Nat.pair (Nat.pair (bitCode (typePayload t)) tail + 1) (bitCode (putTokens ts))
  have flag : Scalar.value (comp snd pop) x = tail := by
    simp only [x, comp, popValue, snd, Nat.add_sub_cancel, Nat.unpair_pair]
  rw [stepFast, dispatch_value, flag, ite_eq_right ok]
  rw [pair_value]
  rw [flag]
  exact congrArg (Nat.pair tail) (addValue t tail ts)

private theorem firstValue : Scalar.value stepFast initial = middle := by
  have shape : initial = Nat.pair (Nat.pair (bitCode (typePayload C))
      (pile [A,P4PreparedEliminationRoot.B]) + 1) (bitCode (putTokens (contextTokens []))) := by
    decide +kernel
  rw [shape, stepValue _ _ _ (by decide +kernel)]
  exact congrArg (Nat.pair _) (congrArg (fun ts => bitCode (putTokens ts)) (contextTokens.eq_2 C []).symm)

private theorem secondValue : Scalar.value stepFast middle = final := by
  have shape : middle = Nat.pair (Nat.pair (bitCode (typePayload P4PreparedEliminationRoot.B))
      (pile [A]) + 1) (bitCode (putTokens (contextTokens [C]))) := by decide +kernel
  rw [shape, stepValue _ _ _ (by decide +kernel)]
  exact congrArg (Nat.pair _) (congrArg (fun ts => bitCode (putTokens ts))
    (contextTokens.eq_2 P4PreparedEliminationRoot.B [C]).symm)

private theorem lastValue : Scalar.value stepFast final = final := by
  rw [stepFast, dispatch_value]
  have h : Scalar.value (comp snd pop) final = 0 := by
    simp only [final, comp, snd, popValue]
    decide +kernel
  rw [h, ite_eq_left rfl]
  rfl

private theorem afterTwo (n : Nat) : ((Scalar.value stepFast)^[n+2]) initial = final := by
  induction n with
  | zero =>
    rw [Function.iterate_succ_apply', Function.iterate_one, firstValue, secondValue]
  | succ n ih =>
    rw [Function.iterate_succ_apply', ih, lastValue]

private theorem iteration : Hit ceiling (repeatStep stepFast) (Nat.pair initial 75) := by
  apply boundedLoop _ _ _ budget _ (by unfold B; decide +kernel) (by decide) (by decide) (by decide +kernel)
  · intro j _
    match j with
    | 0 => exact first
    | 1 => rw [Function.iterate_one, firstValue]; exact second
    | n+2 => rw [afterTwo]; exact stationary
  · intro j _
    match j with
    | 0 => exact (by unfold B; decide +kernel : B 512 initial)
    | 1 => rw [Function.iterate_one, firstValue]; unfold B; decide +kernel
    | n+2 => rw [afterTwo]; unfold B; decide +kernel

theorem buildAtCap :
    (Scalar.code buildFast).evaln ceiling contextBuildInput = some contextFrame := by
  have full : contextBuildInput < ceiling := by decide +kernel
  have seed : Hit ceiling (pair (pair fst (lit (bitCode (putTokens (contextTokens []))))) snd)
      contextBuildInput :=
    both (both (f full) (constHit full (by decide +kernel))) (s full)
  have args : Scalar.value (pair (pair fst (lit (bitCode (putTokens (contextTokens []))))) snd)
      contextBuildInput = Nat.pair initial 75 := by decide +kernel
  have run := chain seed (by rw [args]; exact iteration)
  have output : Scalar.value (comp (repeatStep stepFast)
      (pair (pair fst (lit (bitCode (putTokens (contextTokens []))))) snd)) contextBuildInput = final := by
    simp only [comp, args, repeatStep, Nat.unpair_pair]
    exact afterTwo 73
  have project : Hit ceiling (comp snd (comp (repeatStep stepFast)
      (pair (pair fst (lit (bitCode (putTokens (contextTokens []))))) snd))) contextBuildInput :=
    chain run (s (by rw [output]; decide +kernel))
  rw [buildFast]
  refine project.trans (congrArg some ?_)
  rw [comp_value, output]
  simp only [snd, final, Nat.unpair_pair]

theorem widthAfterReader
    (parsed : P4BoundedOrderedFields.reader.evaln ceiling raw = some orderedStack) :
    ContextWidthRepair.widthCode.evaln ceiling raw = some 38 :=
  widthAfterReaderAndBuild parsed buildAtCap

#print axioms buildAtCap
#print axioms widthAfterReader
end Roadmap45.ContextBuild
