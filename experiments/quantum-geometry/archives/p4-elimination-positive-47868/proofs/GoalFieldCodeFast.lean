import Batteries.Tactic.OpenPrivate
import PairHalf
import D5.S0.Rewriting.TypedSKGoalCodec
import D5.S0.Rewriting.TypedSKRunCode

set_option autoImplicit false
namespace D5.S0.Rewriting.GoalFieldCodeFast

open Nat.Partrec (Code)
open TypedSKCodec (Bits)
open TypedSKValueCodec (bitCode bitDecode bitDecode_exact)
open Lax51Proofs.RamToTM (bitsValue)

open private field readField readField_exact typeField contextFields
  from D5.S0.Rewriting.TypedSKGoalCodec
open private Scalar Scalar.code Scalar.value Scalar.correct
  arg lit inc fst snd comp pair repeatStep pred add choose below add_value below_value
  from D5.S0.Rewriting.TypedSKRunCode

private def quotientTwo (operand : Scalar) : Scalar := comp fst (comp P4PairHalf.halve operand)
private def residueTwo (operand : Scalar) : Scalar := comp snd (comp P4PairHalf.halve operand)

private theorem half_value (operand : Scalar) (n : Nat) :
    Scalar.value (quotientTwo operand) n = Scalar.value operand n / 2 := by
  simp [quotientTwo, comp, fst, P4PairHalf.halve_value]

private theorem low_value (operand : Scalar) (n : Nat) :
    Scalar.value (residueTwo operand) n = Scalar.value operand n % 2 := by
  simp [residueTwo, comp, snd, P4PairHalf.halve_value]

/-- A positive result carries the unchanged width/value codec for both fields. -/
def result (parsed : Option (Bits × Bits)) : Nat :=
  match parsed with
  | none => 0
  | some (payload, tail) => Nat.pair (bitCode payload) (bitCode tail) + 1

private def active (input old : Bits) : Nat :=
  Nat.pair 0 (Nat.pair (bitCode input)
    (Nat.pair old.length (Nat.pair (bitsValue old) (2 ^ old.length))))

private def settled (value : Nat) : Nat := Nat.pair 1 value

private def beginState : Scalar :=
  pair (lit 0) (pair arg (pair (lit 0) (pair (lit 0) (lit 1))))

private def remaining : Scalar := comp fst snd
private def accumulated : Scalar := comp snd snd
private def width : Scalar := comp fst remaining
private def numeral : Scalar := comp snd remaining
private def count : Scalar := comp fst accumulated
private def value : Scalar := comp fst (comp snd accumulated)
private def weight : Scalar := comp snd (comp snd accumulated)

private def consumed : Scalar :=
  pair (comp pred width) (quotientTwo numeral)

private def terminate : Scalar :=
  pair (lit 1) (comp inc (pair (pair count value) consumed))

private def afterPayload : Scalar :=
  pair (comp pred (comp pred width)) (quotientTwo (quotientTwo numeral))

private def appendPayload : Scalar :=
  pair (comp inc count)
    (pair (choose (residueTwo (quotientTwo numeral)) value (add value weight)) (add weight weight))

private def proceed : Scalar := pair (lit 0) (pair afterPayload appendPayload)

-- On a continuation bit we require a payload position, even for zero
-- value. A zero continuation terminates and leaves every suffix bit intact.
private def step : Scalar :=
  choose fst
    (choose width (lit (settled 0))
      (choose (residueTwo numeral) terminate
        (below (lit 1) width proceed (lit (settled 0)))))
    arg

private def finish : Scalar := choose fst (lit 0) snd

private def parse : Scalar :=
  comp finish (comp (repeatStep step) (pair beginState (comp inc fst)))

private def validate : Scalar :=
  comp (repeatStep (quotientTwo arg)) (pair snd fst)

/-- One fixed natural-number object code, with an explicit zero rejection. -/
def reader : Code := Scalar.code (choose validate parse (lit 0))

private theorem initialize_value (bits : Bits) :
    Scalar.value beginState (bitCode bits) = active bits [] := by
  rfl

private theorem step_settled (out : Nat) :
    Scalar.value step (settled out) = settled out := by
  simp [step, settled, choose, fst, arg]

private theorem finish_settled (out : Nat) :
    Scalar.value finish (settled out) = out := by
  simp [finish, settled, choose, fst, snd]

private theorem value_append_bit (old : Bits) (bit : Bool) :
    bitsValue (old ++ [bit]) = bitsValue old + bit.toNat * 2 ^ old.length := by
  induction old with
  | nil => cases bit <;> decide
  | cons b old ih =>
    cases bit <;> simp only [List.cons_append, List.length_cons, bitsValue, Nat.bit_val,
      ih, Nat.pow_succ, Bool.toNat_false, Bool.toNat_true, zero_mul, one_mul] <;> omega

private theorem step_empty (acc : Bits) :
    Scalar.value step (active [] acc) = settled 0 := by
  simp [step, active, width, remaining, bitCode, choose, comp, fst, snd, lit]

private theorem step_truncated (acc : Bits) :
    Scalar.value step (active [true] acc) = settled 0 := by
  simp [step, active, width, numeral, remaining, bitCode, bitsValue,
    choose, below_value, low_value, comp, fst, snd, lit]

private theorem step_end (tail acc : Bits) :
    Scalar.value step (active (false :: tail) acc) = settled (result (some (acc, tail))) := by
  simp only [step, active, width, remaining, numeral, terminate, count, value,
    accumulated, consumed, settled, result, bitCode, choose, pair, comp, fst, snd, inc, pred, lit,
    low_value, half_value, Nat.unpair_pair, List.length_cons,
    bitsValue, Nat.bit_val, Bool.toNat_false]
  simp

private theorem step_payload (b : Bool) (tail acc : Bits) :
    Scalar.value step (active (true :: b :: tail) acc) = active tail (acc ++ [b]) := by
  have rem1 (x : Nat) : (2 * x + 1) % 2 = 1 := by omega
  have half1 (x : Nat) : (2 * x + 1) / 2 = x := by omega
  cases b <;>
    simp [step, active, width, remaining, numeral, proceed, afterPayload,
      appendPayload, count, value, weight, accumulated, choose, below_value, pair, comp,
      fst, snd, inc, pred, lit, low_value, half_value, add_value,
      bitCode, value_append_bit, Nat.pow_succ, Nat.mul_two, bitsValue, Nat.bit_val,
      rem1, half1]

private theorem parsed (bits acc : Bits) (ticks : Nat) (enough : bits.length < ticks) :
    Scalar.value finish ((Scalar.value step)^[ticks] (active bits acc)) =
      result ((readField bits).map fun (payload, tail) => (acc ++ payload, tail)) := by
  induction bits using readField.induct generalizing acc ticks with
  | case1 tail =>
      cases ticks with
      | zero => omega
      | succ ticks =>
        rw [Function.iterate_succ_apply, step_end, Function.iterate_fixed (step_settled _),
          finish_settled]
        simp [readField]
  | case2 b tail ih =>
      cases ticks with
      | zero => omega
      | succ ticks =>
        rw [Function.iterate_succ_apply, step_payload,
          ih (acc ++ [b]) ticks (by simp at enough; omega)]
        cases h : readField tail <;> simp [readField, h, List.append_assoc]
  | case3 bits malformed notPair =>
      cases bits with
      | nil =>
        cases ticks with
        | zero => omega
        | succ ticks =>
          rw [Function.iterate_succ_apply, step_empty, Function.iterate_fixed (step_settled _),
            finish_settled]
          rfl
      | cons b bits =>
        cases b with
        | false => exact (malformed bits rfl).elim
        | true =>
          cases bits with
          | cons b tail => exact (notPair b tail rfl).elim
          | nil =>
            cases ticks with
            | zero => omega
            | succ ticks =>
              rw [Function.iterate_succ_apply, step_truncated,
                Function.iterate_fixed (step_settled _), finish_settled]
              rfl

private theorem parse_value (bits : Bits) :
    Scalar.value parse (bitCode bits) = result (readField bits) := by
  simp only [parse, comp, pair, repeatStep, inc, fst, bitCode, Nat.unpair_pair]
  change Scalar.value finish ((Scalar.value step)^[bits.length + 1]
    (Scalar.value beginState (bitCode bits))) = _
  rw [initialize_value, parsed _ [] _ (by omega)]
  cases readField bits <;> rfl

private theorem validate_value (input : Nat) :
    Scalar.value validate input = input.unpair.2 / 2 ^ input.unpair.1 := by
  simp only [validate, comp, pair, repeatStep, Nat.unpair_pair, snd, fst]
  have loop (n bits : Nat) : ((Scalar.value (quotientTwo arg))^[n]) bits = bits / 2 ^ n := by
    induction n with
    | zero => simp
    | succ n ih =>
      rw [Function.iterate_succ_apply', half_value]
      change ((Scalar.value (quotientTwo arg))^[n]) bits / 2 = _
      rw [ih, Nat.div_div_eq_div_mul, Nat.pow_succ]
  exact loop _ _

/-- Numeric failures and field syntax failures both return zero. On success
the two result coordinates use exactly the existing bit codec. -/
theorem reader_eval (input : Nat) :
    reader.eval input = Part.some (result ((bitDecode input).bind readField)) := by
  rw [reader, Scalar.correct]
  simp only [choose, validate_value, lit]
  by_cases h : input.unpair.2 < 2 ^ input.unpair.1
  · rw [ite_eq_left (Nat.div_eq_of_lt h)]
    unfold bitDecode
    rw [ite_eq_left h, Option.bind_some]
    let bits := Lax51Proofs.RamToTM.fixedBits input.unpair.1 input.unpair.2
    have exactInput : input = bitCode bits :=
      (bitDecode_exact _ _).mp (by simp [bitDecode, h, bits])
    rw [show Scalar.value parse input = result (readField bits) by
      rw [exactInput, parse_value]]
  · have nonzero : input.unpair.2 / 2 ^ input.unpair.1 ≠ 0 := by
      exact Nat.ne_of_gt (Nat.div_pos (Nat.le_of_not_gt h) (Nat.two_pow_pos _))
    simp [bitDecode, h, nonzero, result]

/-- This is the very field relation used by the goal codec. -/
theorem reader_field (bits payload tail : Bits) (h : bits = field payload tail) :
    reader.eval (bitCode bits) = Part.some (Nat.pair (bitCode payload) (bitCode tail) + 1) := by
  rw [reader_eval, (bitDecode_exact _ _).mpr rfl, Option.bind_some,
    (readField_exact _ _ _).mpr h]
  rfl

theorem reader_goal (context : List TypedSK.Ty) (goal : TypedSK.Ty) :
    reader.eval (TypedSKGoalCodec.encode context goal) =
      Part.some (Nat.pair (bitCode (TypedSKCodec.encodeResult (.accepted goal)))
        (bitCode (contextFields context)) + 1) :=
  reader_field _ _ _ rfl

/-- Every successful code result determines the exact payload and untouched suffix. -/
theorem reader_success_iff (input : Nat) (payload tail : Bits) :
    reader.eval input = Part.some (result (some (payload, tail))) ↔
      input = bitCode (field payload tail) := by
  constructor
  · intro ran
    rw [reader_eval] at ran
    have equal := Part.some_inj.mp ran
    cases decoded : bitDecode input with
    | none => simp [decoded, result] at equal
    | some bits =>
      have exactInput := (bitDecode_exact _ _).mp decoded
      cases found : readField bits with
      | none => simp [decoded, found, result] at equal
      | some out =>
        rcases out with ⟨outPayload, outTail⟩
        have coordinates : bitCode outPayload = bitCode payload ∧ bitCode outTail = bitCode tail := by
          simpa [decoded, found, result] using equal
        have injective {a b : Bits} (same : bitCode a = bitCode b) : a = b :=
          Option.some.inj <| ((bitDecode_exact _ _).mpr rfl).symm.trans
            ((bitDecode_exact _ _).mpr same)
        have payloadEqual := injective coordinates.1
        have tailEqual := injective coordinates.2
        subst outPayload
        subst outTail
        rw [exactInput, (readField_exact _ _ _).mp found]
  · rintro rfl
    exact reader_field _ _ _ rfl

/-- A successful finite evaluation is possible exactly for the original field framing. -/
theorem evaln_success_iff (input : Nat) (payload tail : Bits) :
    (∃ budget, reader.evaln budget input = some (result (some (payload, tail)))) ↔
      input = bitCode (field payload tail) := by
  rw [← reader_success_iff, Part.eq_some_iff, Code.evaln_complete]
  rfl

example : reader.eval (bitCode []) = Part.some 0 := by rw [reader_eval]; rfl
example : reader.eval (bitCode [true]) = Part.some 0 := by
  rw [reader_eval, (bitDecode_exact _ _).mpr rfl]
  rfl
example : reader.eval (bitCode [true, false]) = Part.some 0 := by
  rw [reader_eval, (bitDecode_exact _ _).mpr rfl]
  rfl
example : reader.eval (Nat.pair 1 2) = Part.some 0 := by
  simp [reader_eval, bitDecode, result]

end D5.S0.Rewriting.GoalFieldCodeFast
