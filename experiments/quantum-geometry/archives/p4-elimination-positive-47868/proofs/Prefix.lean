import ReplayResults
import GoalFieldCodeFast
import PairPredecessor
import D5.S0.Rewriting.TypedSKProofWire
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4PositiveEndpoint
open Nat.Partrec (Code)
open TypedSK (Ty Term)
open TypedSKCodec (Bits encodeInput encodeResult putToken putTokens tyTokens termTokens contextTokens)
open TypedSKValueCodec (bitCode bitDecode)
open TypedSKGoalCodec (encode)
open Lax51Proofs.RamToTM (bitsValue)
open private putNat from D5.S0.Rewriting.TypedSKCodec
open private typeField contextFields rest_lt_field from D5.S0.Rewriting.TypedSKGoalCodec
open private Scalar Scalar.mk Scalar.code Scalar.value Scalar.correct arg lit fst snd inc comp pair choose
  repeatStep dispatch dispatch_value add add_value sub sub_value comp_eval pair_eval left_eval right_eval
  from D5.S0.Rewriting.TypedSKRunCode
open private quotientTwo half_value validate parse from GoalFieldCodeFast

private def read : Scalar := choose validate parse (lit 0)
private def nextField : Scalar := comp P4PairPredecessor.fast read

private theorem next_exact (Γ : List Ty) (a : Ty) :
    Scalar.value nextField (encode Γ a) =
      Nat.pair (bitCode (encodeResult (.accepted a))) (bitCode (contextFields Γ)) := by
  have eq := Part.some_inj.mp ((Scalar.correct read (encode Γ a)).symm.trans
    (GoalFieldCodeFast.reader_goal Γ a))
  simp only [nextField, comp, P4PairPredecessor.fast_value, eq, Nat.add_sub_cancel]

private def widthStep : Scalar :=
  let field := comp nextField fst
  let payloadWidth := comp fst (comp fst field)
  dispatch fst arg (pair (comp snd field) (add snd (add payloadWidth (lit 2))))

private def width (Γ : List Ty) : Nat := (putTokens (contextTokens Γ)).length

private theorem concat (tokens other : List TypedSKCodec.Token) :
    putTokens (tokens ++ other) = putTokens tokens ++ putTokens other := by
  have nut (n : Nat) (x y : Bits) : putNat n (x ++ y) = putNat n x ++ y := by
    induction n with
    | zero => rfl
    | succ n ih => simp only [putNat, ih, List.cons_append]
  induction tokens with
  | nil => rfl
  | cons t rest ih =>
    rw [List.cons_append, putTokens, ih, putTokens]
    cases t <;> simp only [putToken, List.cons_append, nut]

private theorem width_cons (a : Ty) (Γ : List Ty) :
    width (a :: Γ) = width Γ + (encodeResult (.accepted a)).length + 2 := by
  simp only [width, contextTokens, concat, List.length_append, encodeResult,
    List.length_cons, putTokens, putToken, List.length_nil]
  omega

private theorem width_bound (Γ : List Ty) : 3 ≤ width Γ := by
  induction Γ with
  | nil => decide
  | cons a Γ ih => rw [width_cons]; omega

private theorem step_empty (n : Nat) :
    Scalar.value widthStep (Nat.pair (bitCode (contextFields [])) n) =
      Nat.pair (bitCode (contextFields [])) n := by
  simp only [widthStep, dispatch_value, fst, Nat.unpair_pair, show bitCode (contextFields []) = 0 from rfl,
    ite_true, arg, id_eq]

private theorem step_cons (a : Ty) (Γ : List Ty) (n : Nat) :
    Scalar.value widthStep (Nat.pair (bitCode (contextFields (a::Γ))) n) =
      Nat.pair (bitCode (contextFields Γ)) (n+(encodeResult (.accepted a)).length+2) := by
  have positive : bitCode (contextFields (a :: Γ)) ≠ 0 := by
    intro h
    have zero := congrArg (fun m : Nat => m.unpair.1) h
    simp only [bitCode, Nat.unpair_pair, contextFields] at zero
    have longer := rest_lt_field (encodeResult (.accepted a)) (contextFields Γ)
    exact (Nat.ne_of_gt ((Nat.zero_le _).trans_lt longer)) zero
  have readout : Scalar.value nextField (bitCode (contextFields (a :: Γ))) = _ := next_exact Γ a
  simp only [widthStep, dispatch_value, fst, Nat.unpair_pair, positive, ite_false, comp, pair, snd,
    add_value, lit, readout]
  simp only [bitCode, Nat.unpair_pair]
  congr 1

private theorem accumulate (Γ : List Ty) (fuel n : Nat) (enough : Γ.length ≤ fuel) :
    ((Scalar.value widthStep)^[fuel]) (Nat.pair (bitCode (contextFields Γ)) n) =
      Nat.pair 0 (n + (width Γ - 3)) := by
  induction Γ generalizing fuel n with
  | nil =>
    rw [Function.iterate_fixed (step_empty n)]
    rfl
  | cons a Γ ih =>
    cases fuel with
    | zero => simp at enough
    | succ fuel =>
      rw [Function.iterate_succ_apply, step_cons, ih _ _ (by simpa using enough), width_cons]
      have lower := width_bound Γ
      congr 1
      omega

def contextWidth : Scalar :=
  let tail := comp snd nextField
  comp snd (comp (repeatStep widthStep) (pair (pair tail (lit 3)) fst))

theorem context_width (Γ : List Ty) (a : Ty) :
    Scalar.value contextWidth (encode Γ a) = (putTokens (contextTokens Γ)).length := by
  have length : (Γ : List Ty).length ≤ (encode Γ a).unpair.1 := by
    have lower : Γ.length ≤ (contextFields Γ).length := by
      induction Γ with
      | nil => exact Nat.zero_le _
      | cons b Γ ih =>
        have next := rest_lt_field (encodeResult (.accepted b)) (contextFields Γ)
        exact Nat.succ_le_of_lt (ih.trans_lt next)
    have longer := rest_lt_field (encodeResult (.accepted a)) (contextFields Γ)
    simp only [encode, bitCode, Nat.unpair_pair, typeField]
    omega
  simp only [contextWidth, comp, repeatStep, pair, fst, snd, lit, Nat.unpair_pair, next_exact]
  rw [accumulate Γ _ _ length, Nat.unpair_pair]
  have lower := width_bound Γ
  change 3+(width Γ-3) = width Γ
  omega

#print axioms context_width
end D5.S0.Rewriting.P4PositiveEndpoint
