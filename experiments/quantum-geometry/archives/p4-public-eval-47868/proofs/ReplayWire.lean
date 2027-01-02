import EvalLaws
import ReplayResults
import TypeFieldAST
import BitmapRoundCode
import PairHalf
import D5.S0.Rewriting.TypedSKProofWire
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4FirstReplay

open Nat.Partrec (Code)
open Lax51Proofs.RamToTM (bitsValue)
open TypedSK (Ty Term)
open TypedSKCodec (Bits encodeInput encodeResult contextTokens termTokens putTokens)
open TypedSKProofAcceptance (Evidence)
open TypedSKValueCodec (bitCode packRun)
open private packets_append from TypeFieldAST
open private multiply from BitmapRoundCode
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd lit comp pair add add_value sub sub_value repeatStep choose
  from D5.S0.Rewriting.TypedSKRunCode

private theorem concat_value (pre tail : Bits) :
    bitsValue (pre ++ tail) = bitsValue pre + 2 ^ pre.length * bitsValue tail := by
  induction pre with
  | nil => simp [bitsValue]
  | cons bit pre ih =>
    simp only [List.cons_append, List.length_cons, bitsValue, ih, Nat.pow_succ]
    rw [Nat.mul_comm (2^pre.length) 2]
    cases bit <;> simp only [Nat.mul_assoc, Nat.bit, Nat.mul_add, Bool.cond_true, Bool.cond_false, Nat.add_right_comm]

private def halve : Scalar := comp fst P4PairHalf.halve

private theorem halved (n : Nat) : Scalar.value halve n = n / 2 := by
  simp [halve, comp, fst, P4PairHalf.halve_value]

private theorem shift_value (n k : Nat) : ((Scalar.value halve)^[k]) n = n / 2 ^ k := by
  induction k with
  | zero => simp
  | succ j ih =>
    rw [Function.iterate_succ_apply', halved, ih, Nat.div_div_eq_div_mul, Nat.pow_succ]

-- Input is (context-and-term bit code, size of the context packet).
private def strip : Scalar := comp (repeatStep halve) (pair (comp snd fst) snd)
private def size : Scalar := sub (comp fst fst) snd
private def termInEmptyContext : Scalar :=
  pair (add size (lit 3)) (add (comp multiply (pair strip (lit 8))) (lit 3))

private theorem width_shift (pre tail : Bits) (small : bitsValue pre < 2^pre.length) :
    bitsValue (pre ++ tail) / 2^pre.length = bitsValue tail := by
  rw [concat_value, Nat.add_comm]
  rw [Nat.mul_add_div (Nat.two_pow_pos _), Nat.div_eq_of_lt small, Nat.add_zero]

private theorem pre_fits (pre : Bits) : bitsValue pre < 2 ^ pre.length := by
  induction pre with
  | nil => simp [bitsValue]
  | cons b rest ih =>
    cases b <;> simp only [List.length_cons, Nat.pow_succ, bitsValue, Nat.bit, Bool.cond_false, Bool.cond_true] <;> omega

private theorem term_code_rebuilt (Γ : List Ty) (t : Term) :
    Scalar.value termInEmptyContext
      (Nat.pair (bitCode (encodeInput Γ t)) (putTokens (contextTokens Γ)).length) =
      bitCode (encodeInput [] t) := by
  let context := putTokens (contextTokens Γ)
  let payload := putTokens (termTokens t)
  have joined : encodeInput Γ t = context ++ payload := by
    unfold encodeInput
    exact packets_append _ _
  have clear : encodeInput [] t = [true,true,false] ++ payload := by
    unfold encodeInput
    rw [packets_append]
    rfl
  rw [joined, clear]
  change Scalar.value termInEmptyContext (Nat.pair (bitCode (context ++ payload)) context.length) = _
  simp only [termInEmptyContext, strip, size, add_value, sub_value, comp, pair, fst, snd,
    Nat.unpair_pair, lit, repeatStep, shift_value, bitCode, List.length_append]
  rw [width_shift context payload (pre_fits context)]
  simp [multiply, List.length, bitsValue, Nat.add_comm]
  omega

private theorem context_width (Γ : List Ty) : 3 ≤ (putTokens (contextTokens Γ)).length := by
  induction Γ with
  | nil => decide
  | cons a Γ ih =>
    simp only [contextTokens, packets_append, List.length_append]
    omega

private theorem empty_when_short (Γ : List Ty) (short : (putTokens (contextTokens Γ)).length ≤ 3) :
    Γ = [] := by
  cases Γ with
  | nil => rfl
  | cons a Γ =>
    have old := context_width Γ
    simp only [contextTokens, packets_append, List.length_append] at short
    change (putTokens (contextTokens Γ)).length + (putTokens (TypedSKCodec.tyTokens a)).length + 3 ≤ 3 at short
    omega

private def rebase : Scalar := choose (sub snd (lit 3)) fst termInEmptyContext

theorem term_code_exact (Γ : List Ty) (t : Term) :
    Scalar.value rebase (Nat.pair (bitCode (encodeInput Γ t)) (putTokens (contextTokens Γ)).length) =
      bitCode (encodeInput [] t) := by
  simp only [rebase, choose, fst, sub_value, snd, lit, Nat.unpair_pair]
  by_cases zero : (putTokens (contextTokens Γ)).length - 3 = 0
  · have eq := empty_when_short Γ (Nat.sub_eq_zero_iff_le.mp zero)
    rw [ite_eq_left zero, eq]
  · rw [ite_eq_right zero]
    exact term_code_rebuilt Γ t

-- Input: ((original request, context width), ((proof frame, normal frame), (check fuel, evaluation fuel))).
private def request : Scalar := comp fst fst
private def contextSize : Scalar := comp snd fst
private def frames : Scalar := comp fst snd
private def fuels : Scalar := comp snd snd
private def term : Scalar := comp rebase (pair (comp fst frames) contextSize)
private def normalTerm : Scalar := comp rebase (pair (comp snd frames) contextSize)
private def encodePositive : Scalar :=
  pair request (pair (lit 0) (pair term (pair normalTerm fuels)))

/-- Serialize the same positive certificate from a balanced frame packet.
The observed context prefix is replaced by the canonical empty context. -/
def serialize : Code := Scalar.code encodePositive

-- Do not carry the checked type frame or any fault tag through the serializer.
private def replayFields : Scalar :=
  pair (comp snd (comp snd snd)) (pair (comp fst fst) (comp fst snd))

private def framesAndFuels : Scalar :=
  pair (pair fst (comp fst snd)) (comp snd snd)

/-- Input: (original request, (computed proof frame, context width)).
The two original machines calculate both fuel fields and the normal frame. -/
def wire : Code :=
  let runs := Code.comp (Scalar.code replayFields) (Code.comp both .left)
  let frames := Code.comp (Scalar.code framesAndFuels) (Code.pair .left runs)
  .comp serialize (.pair (.pair .left (.comp .right .right)) (.comp frames .right))

theorem emits (Γ : List Ty) (a : Ty) (t : Term) (e : Evidence)
    (found : TypedSKProofEvidence.extract Γ a = some (t, e)) :
    wire.eval (Nat.pair (TypedSKGoalCodec.encode Γ a)
      (Nat.pair (bitCode (encodeInput Γ t)) (putTokens (contextTokens Γ)).length)) =
      Part.some (TypedSKProofWire.encode Γ a t e) := by
  simp only [wire, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair,
    extract_replay Γ a t e found, Part.bind_some, Part.map_some, serialize, Scalar.correct,
    replayFields, framesAndFuels, pair, comp, fst, snd, packRun,
    TypedSKValueCodec.packRunFrame, TypedSKValueCodec.runFields]
  unfold encodePositive
  simp only [request, term, normalTerm, contextSize, frames, fuels, fst, snd, lit, pair, comp,
    Nat.unpair_pair, term_code_exact]
  rfl

#print axioms emits
end D5.S0.Rewriting.P4FirstReplay
