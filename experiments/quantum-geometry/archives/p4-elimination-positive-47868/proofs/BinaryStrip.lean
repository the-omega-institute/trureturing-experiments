import Strip
import FastGoalHalving
import WideNumeral
import ProofTermFrames

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.BinaryStrip

open Nat.Partrec (Code)
open D5.S0.Rewriting
open TypedSK (Ty Term)
open TypedSKCodec (encodeInput)
open TypedSKValueCodec (bitCode)
open Lax51Proofs.RamToTM (bitsValue)
open P4Radix.ImportWord (word limit convert convert_value)
open P4WideNumeral (assemble assemble_value)
open P4PositiveEndpoint (strip strip_exact)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd comp pair lit sub sub_value
  repeatStep dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private comp_value from CheckedCompact
open private pair_value from AbstractWalk
open private shiftDown shift_value from FastGoalHalving
open private validate_value from GoalFieldCodeFast
open private minusFour from Strip
open private literal literal_value from StreamJoin
open private lessFlag lessFlag_value from PairBoundaryCode
open private pre_fits from ReplayWire
open private width from Prefix

private theorem shift_many (d initial rounds : Nat) (fits : initial < limit d) :
    ((Scalar.value (shiftDown d))^[rounds]) (word d initial) =
      word d (initial / 2^rounds) := by
  induction rounds with
  | zero => simp
  | succ rounds ih =>
    rw [Function.iterate_succ_apply', ih, shift_value _ _ ((Nat.div_le_self _ _).trans_lt fits),
      Nat.div_div_eq_div_mul, pow_succ]

private def dividePow (d : Nat) : Scalar :=
  comp (assemble d) (comp (repeatStep (shiftDown d)) (pair (comp (convert d) fst) snd))

private theorem divide_pow (d n k : Nat) (fits : n < limit d) :
    Scalar.value (dividePow d) (Nat.pair n k) = n / 2^k := by
  simp only [dividePow, comp_value, pair_value, fst, snd, Nat.unpair_pair,
    convert_value d n fits, repeatStep, shift_many _ _ _ fits,
    assemble_value _ _ ((Nat.div_le_self _ _).trans_lt fits)]

private def boundedStrip (d : Nat) : Scalar :=
  let dropped := sub fst (lit 3)
  let shifted := comp (dividePow d) (pair (comp snd snd) dropped)
  pair (sub (comp fst snd) dropped) (dispatch dropped shifted (comp minusFour shifted))

private theorem bounded_strip (d w l n : Nat) (fits : n < limit d) :
    Scalar.value (boundedStrip d) (Nat.pair w (Nat.pair l n)) =
      Scalar.value strip (Nat.pair w (Nat.pair l n)) := by
  simp only [boundedStrip, strip, comp_value, pair_value, sub_value, fst, snd, lit,
    Nat.unpair_pair, dispatch_value, divide_pow _ _ _ fits, validate_value]

/-- Faster numeric shifting in a finite binary block, with the original
operator retained for inputs outside the checked numeric range. -/
def scalar (d : Nat) : Scalar :=
  dispatch (comp lessFlag (pair (comp snd snd) (literal 5 (limit d)))) strip (boundedStrip d)

theorem scalar_eq (d w l n : Nat) :
    Scalar.value (scalar d) (Nat.pair w (Nat.pair l n)) =
      Scalar.value strip (Nat.pair w (Nat.pair l n)) := by
  by_cases fits : n < limit d
  · simpa only [scalar, dispatch_value, comp_value, pair_value, lessFlag_value,
      snd, literal_value, Nat.unpair_pair, fits, ite_true, one_ne_zero, ite_false]
      using bounded_strip d w l n fits
  · simp only [scalar, dispatch_value, comp_value, pair_value, lessFlag_value,
      snd, literal_value, Nat.unpair_pair, fits, ite_false, ite_true]

def run (d : Nat) : Code := Scalar.code (scalar d)

theorem exact_strip (d : Nat) (Γ : List Ty) (t : Term) :
    (run d).eval (Nat.pair (width Γ) (bitCode (encodeInput Γ t))) =
      Part.some (bitCode (encodeInput [] t)) := by
  rw [run, Scalar.correct]
  change Part.some (Scalar.value (scalar d)
    (Nat.pair (width Γ) (Nat.pair (encodeInput Γ t).length (bitsValue (encodeInput Γ t))))) = _
  rw [scalar_eq]
  exact congrArg Part.some (strip_exact Γ t)

#print axioms scalar_eq
#print axioms exact_strip

end Roadmap45.BinaryStrip
