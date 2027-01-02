import Batteries.Tactic.OpenPrivate
import GoalFieldCodeFast
import PairHalf
import FastGoalHalving
import D5.S0.Rewriting.TypedSKGoalCodec
import D5.S0.Rewriting.TypedSKRunCode

set_option autoImplicit false
namespace D5.S0.Rewriting.GoalFieldBalanced

open Nat.Partrec (Code)
open TypedSKCodec (Bits)
open TypedSKValueCodec (bitCode bitDecode bitDecode_exact)
open Lax51Proofs.RamToTM (bitsValue)

open private Scalar Scalar.code Scalar.value Scalar.correct
  arg lit inc fst snd comp pair repeatStep pred add choose below add_value below_value
  from D5.S0.Rewriting.TypedSKRunCode

open private quotientTwo residueTwo validate parse step width remaining numeral count value weight accumulated consumed terminate afterPayload appendPayload proceed beginState finish settled from GoalFieldCodeFast

private def new_quotientTwo (operand : Scalar) : Scalar := comp fst (comp P4FastGoalHalving.halve operand)
private def new_residueTwo (operand : Scalar) : Scalar := comp snd (comp P4FastGoalHalving.halve operand)

private theorem half_value (operand : Scalar) (n : Nat) :
    Scalar.value (new_quotientTwo operand) n = Scalar.value operand n / 2 := by
  simp [new_quotientTwo, comp, fst, P4FastGoalHalving.halve_value]

private theorem low_value (operand : Scalar) (n : Nat) :
    Scalar.value (new_residueTwo operand) n = Scalar.value operand n % 2 := by
  simp [new_residueTwo, comp, snd, P4FastGoalHalving.halve_value]

/-- A positive result carries the unchanged new_width/new_value codec for both fields. -/
def result (parsed : Option (Bits × Bits)) : Nat :=
  match parsed with
  | none => 0
  | some (payload, tail) => Nat.pair (bitCode payload) (bitCode tail) + 1

private def active (input old : Bits) : Nat :=
  Nat.pair 0 (Nat.pair (bitCode input)
    (Nat.pair old.length (Nat.pair (bitsValue old) (2 ^ old.length))))

private def new_settled (new_value : Nat) : Nat := Nat.pair 1 new_value

private def new_beginState : Scalar :=
  pair (lit 0) (pair arg (pair (lit 0) (pair (lit 0) (lit 1))))

private def new_remaining : Scalar := comp fst snd
private def new_accumulated : Scalar := comp snd snd
private def new_width : Scalar := comp fst new_remaining
private def new_numeral : Scalar := comp snd new_remaining
private def new_count : Scalar := comp fst new_accumulated
private def new_value : Scalar := comp fst (comp snd new_accumulated)
private def new_weight : Scalar := comp snd (comp snd new_accumulated)

private def new_consumed : Scalar :=
  pair (comp pred new_width) (new_quotientTwo new_numeral)

private def new_terminate : Scalar :=
  pair (lit 1) (comp inc (pair (pair new_count new_value) new_consumed))

private def new_afterPayload : Scalar :=
  pair (comp pred (comp pred new_width)) (new_quotientTwo (new_quotientTwo new_numeral))

private def new_appendPayload : Scalar :=
  pair (comp inc new_count)
    (pair (choose (new_residueTwo (new_quotientTwo new_numeral)) new_value (add new_value new_weight)) (add new_weight new_weight))

private def new_proceed : Scalar := pair (lit 0) (pair new_afterPayload new_appendPayload)

-- On a continuation bit we require a payload position, even for zero
-- new_value. A zero continuation terminates and leaves every suffix bit intact.
private def new_step : Scalar :=
  choose fst
    (choose new_width (lit (new_settled 0))
      (choose (new_residueTwo new_numeral) new_terminate
        (below (lit 1) new_width new_proceed (lit (new_settled 0)))))
    arg

private def new_finish : Scalar := choose fst (lit 0) snd

private def new_parse : Scalar :=
  comp new_finish (comp (repeatStep new_step) (pair new_beginState (comp inc fst)))

private def new_validate : Scalar :=
  comp (repeatStep (new_quotientTwo arg)) (pair snd fst)

/-- One fixed natural-number object code, with an explicit zero rejection. -/
def reader : Code := Scalar.code (choose new_validate new_parse (lit 0))

open private comp_value from CheckedCompact
open private choice_value from AbstractWalk
open private pair_value from AbstractWalk

private theorem oldQT_value (x : Scalar) (n : Nat) :
    Scalar.value (quotientTwo x) n = Scalar.value (new_quotientTwo x) n := by
  simp [quotientTwo, new_quotientTwo, comp_value, fst, P4PairHalf.halve_value,
    P4FastGoalHalving.halve_value]

private theorem oldRT_value (x : Scalar) (n : Nat) :
    Scalar.value (residueTwo x) n = Scalar.value (new_residueTwo x) n := by
  simp [residueTwo, new_residueTwo, comp_value, snd, P4PairHalf.halve_value,
    P4FastGoalHalving.halve_value]


private theorem step_same : Scalar.value step = Scalar.value new_step := by
  funext n
  simp only [step, new_step, choice_value]
  have q : ∀ x : Scalar, Scalar.value (quotientTwo x) n = Scalar.value (new_quotientTwo x) n :=
    fun x => oldQT_value x n
  have r : ∀ x : Scalar, Scalar.value (residueTwo x) n = Scalar.value (new_residueTwo x) n :=
    fun x => oldRT_value x n
  simp only [width, remaining, terminate,
    consumed, afterPayload, appendPayload,
    proceed, count, value, weight,
    accumulated, numeral, new_width, new_remaining, new_terminate, new_consumed,
    new_afterPayload, new_appendPayload, new_proceed, new_count, new_value, new_weight, new_accumulated, new_numeral,
    comp_value, pair_value, choice_value, below_value, add_value, q, r, half_value, low_value, settled, new_settled]


private theorem parse_same (n : Nat) : Scalar.value parse n = Scalar.value new_parse n := by
  simp only [parse, new_parse, comp_value, pair_value, repeatStep,
    Nat.unpair_pair]
  rw [step_same]
  rfl

private theorem validate_same (n : Nat) : Scalar.value validate n = Scalar.value new_validate n := by
  simp only [validate, new_validate, comp_value, pair_value, repeatStep,
    Nat.unpair_pair]
  have identical : Scalar.value (quotientTwo arg) =
      Scalar.value (new_quotientTwo arg) := funext (oldQT_value arg)
  rw [identical]

theorem reader_same (n : Nat) : reader.eval n = GoalFieldCodeFast.reader.eval n := by
  rw [reader, GoalFieldCodeFast.reader, Scalar.correct, Scalar.correct]
  simp only [choice_value, ← parse_same, ← validate_same]

#print axioms reader_same
end D5.S0.Rewriting.GoalFieldBalanced

