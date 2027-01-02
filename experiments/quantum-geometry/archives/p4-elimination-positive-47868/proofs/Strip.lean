import Prefix
import Batteries.Tactic.OpenPrivate
set_option autoImplicit false
namespace D5.S0.Rewriting.P4PositiveEndpoint
open Nat.Partrec (Code)
open TypedSK (Ty Term)
open TypedSKCodec (Bits encodeInput encodeResult putToken putTokens tyTokens termTokens contextTokens)
open TypedSKValueCodec (bitCode bitDecode)
open TypedSKGoalCodec (encode)
open Lax51Proofs.RamToTM (bitsValue)
open private Scalar Scalar.mk Scalar.code Scalar.value Scalar.correct arg lit fst snd inc comp pair
  repeatStep dispatch dispatch_value add add_value sub sub_value comp_eval pair_eval left_eval right_eval
  from D5.S0.Rewriting.TypedSKRunCode
open private validate validate_value from GoalFieldCodeFast
open private concat width width_bound from Prefix

private theorem bits_append (xs ys : Bits) :
    bitsValue (xs ++ ys) = bitsValue xs + 2^xs.length * bitsValue ys := by
  induction xs with
  | nil => simp [bitsValue]
  | cons b xs ih =>
    simp only [List.cons_append, bitsValue, ih, List.length_cons, Nat.pow_succ, Nat.bit_val]
    ring

private theorem drop_value (xs ys : Bits) :
    bitsValue (xs ++ ys) / 2^xs.length = bitsValue ys := by
  have fit : bitsValue xs < 2^xs.length := by
    induction xs with
    | nil => decide
    | cons b xs ih =>
      cases b <;> simp only [bitsValue, Nat.bit_val, Bool.toNat_false, Bool.toNat_true,
        List.length_cons, Nat.pow_succ] <;> omega
  rw [bits_append, Nat.add_mul_div_left _ _ (Nat.two_pow_pos _), Nat.div_eq_of_lt fit, Nat.zero_add]

private def minusFour : Scalar := comp (repeatStep P4PairPredecessor.fast) (pair arg (lit 4))

private theorem minus_exact (n : Nat) : Scalar.value minusFour n = n - 4 := by
  simp only [minusFour, comp, repeatStep, pair, arg, id_eq, lit, Nat.unpair_pair]
  have subtracted (count : Nat) : ((Scalar.value P4PairPredecessor.fast)^[count]) n = n-count := by
    induction count with
    | zero => rfl
    | succ count ih =>
      rw [Function.iterate_succ_apply', P4PairPredecessor.fast_value, ih]
      omega
  exact subtracted 4

/-- Keep the final three context bits while shifting. 111 is the last
addAssumption token, and 110 is the emptyContext token. -/
def strip : Scalar :=
  let dropped := sub fst (lit 3)
  let shifted := comp validate (pair dropped (comp snd snd))
  pair (sub (comp fst snd) dropped) (dispatch dropped shifted (comp minusFour shifted))

theorem strip_exact (Γ : List Ty) (t : Term) :
    Scalar.value strip (Nat.pair (width Γ) (bitCode (encodeInput Γ t))) =
      bitCode (encodeInput [] t) := by
  simp only [strip, pair, comp, sub_value, fst, snd, Nat.unpair_pair, lit, dispatch_value,
    validate_value, minus_exact, bitCode, encodeInput, concat, List.length_append, width]
  cases Γ with
  | nil => simp only [show (putTokens (contextTokens [])).length = 3 from rfl,
      Nat.sub_self, ite_true, Nat.pow_zero, Nat.div_one, Nat.sub_zero]
  | cons a Γ =>
    let pre := putTokens (contextTokens Γ ++ tyTokens a)
    let tail := putTokens (termTokens t)
    have ctx : putTokens (contextTokens (a :: Γ)) = pre ++ [true,true,true] := by
      rw [contextTokens, concat]
      rfl
    have empty : putTokens (contextTokens []) = [true,true,false] := rfl
    rw [ctx, empty, List.length_append, List.append_assoc]
    change Nat.pair (pre.length + 3 + tail.length - (pre.length+3-3))
      (if pre.length+3-3 = 0 then bitsValue (pre ++ ([true,true,true] ++ tail)) / 2^(pre.length+3-3)
       else bitsValue (pre ++ ([true,true,true] ++ tail)) / 2^(pre.length+3-3) - 4) =
      Nat.pair (3 + tail.length) (bitsValue ([true,true,false] ++ tail))
    have pos : pre.length ≠ 0 := by
      unfold pre
      rw [concat, List.length_append]
      have hi : 3 ≤ (putTokens (contextTokens Γ)).length := width_bound Γ
      omega
    rw [Nat.add_sub_cancel, ite_eq_right pos, drop_value]
    congr 1
    omega

#print axioms strip_exact
end D5.S0.Rewriting.P4PositiveEndpoint
