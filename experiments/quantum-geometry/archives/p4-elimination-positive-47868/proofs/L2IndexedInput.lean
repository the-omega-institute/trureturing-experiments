import IndexedInput
import L2Window
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.L2Input

open Nat.Partrec (Code)
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Rewriting.P4Radix
open TypedSKCodec (Bits)
open TypedSKValueCodec (bitCode packInput)
open TypedSKExecutableAcceptance (normalizingTarget)
open Roadmap45.RandomAccessTape (Window normalizing_initial_layout)
open Roadmap45.IndexedTapeBlock (writeDigit changedDigit)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd lit inc comp pair
  comp_eval left_eval right_eval pair_eval from D5.S0.Rewriting.TypedSKRunCode
open private constant constant_value from SharedROM

open private read_place from WindowLoad
open private blank_block block_extensional from IndexedInput

/-- Read only the painted input block, then build the original home tape.
`packInput`'s fuel is independent of the initial configuration. -/
private def payload : Code := .comp .right (.comp (ImportWord.loader 6) .left)

private def prefixSeparator : Code := .comp (Digits.push 6) (.pair (Code.const 3) Code.id)

/-- Append one separator by a single indexed write at the explicit length.
Zero padding remains implicit outside the new length. -/
private def appendSeparator : Scalar :=
  let address := pair (pair fst (lit 3)) snd
  pair (comp inc fst) (comp (writeDigit 6) address)

private def suffixSeparators : Nat → Code
  | 0 => Code.id
  | k+1 => .comp (Scalar.code appendSeparator) (suffixSeparators k)

private def homeBody : Code := .comp (suffixSeparators 5) (.comp prefixSeparator payload)

/-- A 64-cell right prefix is padded to 128 and paired with the lower half.
The lower half contains a single explicit blank, represented by leftLen=1. -/
private def asIndexed : Scalar :=
  let whereAt := pair (constant 128) (pair (lit 1) fst)
  let data256 := pair (lit 0) (pair snd (lit 0))
  pair (pair (lit 0) whereAt) data256

def load : Code := .comp (Scalar.code asIndexed) homeBody

def withFuel : Code := .pair load .right

private theorem payload_exact (bs : Bits) (n : Nat) (h : bs.length ≤ 64) :
    payload.eval (packInput (bs,n)) =
      Part.some (Digits.pack 6 (bs.map fun b => if b then 2 else 1)) := by
  rw [payload, comp_eval, comp_eval, left_eval]
  simp only [packInput, Nat.unpair_pair, Part.bind_some, ImportWord.loader_exact 6 bs h,
    right_eval, Six.start, Six.frame, D5.S0.Computability.WordNetwork.initial]

private theorem prefix_exact (xs : List Word) :
    prefixSeparator.eval (Digits.pack 6 xs) = Part.some (Digits.pack 6 (3 :: xs)) := by
  rw [prefixSeparator, comp_eval, pair_eval, Code.eval_const, Code.eval_id,
    Part.bind_some, Part.map_some, Part.bind_some]
  exact Digits.push_exact 6 (3 : Word) xs

private theorem append_exact (xs : List Word) (room : xs.length < 64) :
    (Scalar.code appendSeparator).eval (Digits.pack 6 xs) =
      Part.some (Digits.pack 6 (xs ++ [3])) := by
  have changed : changedDigit (Digits.digit xs) xs.length 3 = Digits.digit (xs ++ [3]) := by
    funext i
    by_cases before : i < xs.length
    · rw [changedDigit, ite_eq_right (by omega)]
      simp only [Digits.digit, List.getElem?_append_left before]
    · have after : xs.length ≤ i := by omega
      rw [changedDigit]
      simp only [Digits.digit, List.getElem?_append_right after, List.getElem?_eq_none after,
        Option.getD_none]
      by_cases atEnd : i = xs.length
      · simp [atEnd]
      · have past : ([(3 : Word)] : List Word).length ≤ i - xs.length := by simp; omega
        simp [atEnd, List.getElem?_eq_none past]
  have write := Roadmap45.IndexedTapeBlock.write_digit_correct 6 (Digits.digit xs)
    xs.length 3 room
  rw [Scalar.correct, Part.some_inj] at write
  rw [Scalar.correct, Part.some_inj]
  simp only [appendSeparator, comp, pair, inc, fst, snd, lit, Digits.pack,
    Nat.unpair_pair, write, changed, List.length_append, List.length_singleton]

private theorem suffix_exact (k : Nat) (xs : List Word) (room : xs.length + k ≤ 64) :
    (suffixSeparators k).eval (Digits.pack 6 xs) =
      Part.some (Digits.pack 6 (xs ++ List.replicate k 3)) := by
  induction k with
  | zero => simp [suffixSeparators, Code.eval_id]
  | succ k ih =>
    rw [suffixSeparators, comp_eval, ih (by omega), Part.bind_some]
    have size : (xs ++ List.replicate k (3 : Word)).length < 64 := by simp; omega
    rw [append_exact _ size, List.append_assoc, List.replicate_succ']

private theorem body_exact (bs : Bits) (n : Nat) (room : bs.length ≤ 58) :
    homeBody.eval (packInput (bs,n)) =
      Part.some (Digits.pack 6 (normalizingTarget.initial bs).tape.right) := by
  rw [homeBody, comp_eval, comp_eval, payload_exact bs n (by omega),
    Part.bind_some, prefix_exact, Part.bind_some]
  rw [suffix_exact _ _ (by simp; omega), (normalizing_initial_layout bs).2]

private theorem window_data (right : List Word) (short : right.length ≤ 64) :
    data (Window.place ⟨[0], right⟩ 256 128) =
      Nat.pair 0 (Nat.pair (Digits.block 6 (Digits.digit right)) 0) := by
  let w := Window.place ⟨[0],right⟩ 256 128
  have lower : Digits.block 7 (fun i => (w.read i).val) = 0 := by
    rw [← blank_block 7 (fun _ => 0) (fun _ => rfl)]
    apply block_extensional
    intro i hi
    have within : i < 256 := by omega
    rw [show w = Window.place ⟨[0],right⟩ 256 128 from rfl, read_place _ _ _ _ within]
    simp only [show i < 128 by omega, ite_true]
    cases 128-(i+1) <;> rfl
  have upper : Digits.block 7 (fun i => (w.read (2^7+i)).val) =
      Digits.block 7 (Digits.digit right) := by
    apply block_extensional
    intro i hi
    have within : 2^7+i < 256 := by omega
    rw [show w = Window.place ⟨[0],right⟩ 256 128 from rfl, read_place _ _ _ _ within]
    simp [Digits.digit]
  have pad : Digits.block 6 (fun i => Digits.digit right (2^6+i)) = 0 := by
    apply blank_block
    intro i
    unfold Digits.digit
    rw [List.getElem?_eq_none (show right.length ≤ 2^6+i by omega)]
    rfl
  unfold data
  rw [Digits.block, lower, upper, Digits.block, pad]

theorem load_exact (bs : Bits) (n : Nat) (room : bs.length ≤ 58) :
    let source := normalizingTarget.initial bs
    load.eval (packInput (bs,n)) =
      Part.some (frame 0 source.state.val (Window.place source.tape 256 128)) := by
  intro source
  have layout := normalizing_initial_layout bs
  have left : source.tape.left = [0] := layout.1
  have right : source.tape.right.length ≤ 64 := by
    change (normalizingTarget.initial bs).tape.right.length ≤ 64
    rw [layout.2]
    simp
    omega
  have stateZero : source.state.val = 0 := by
    change (TypedSKSharedLoop.certificate.image TypedSKSharedLoop.original.start).val = 0
    rw [TypedSKSharedLoop.certificate.startZero]
    rfl
  have same : source.tape = ⟨[0],source.tape.right⟩ := by
    cases ht : source.tape
    rw [ht] at left
    cases left
    rfl
  rw [load, comp_eval, body_exact bs n room, Part.bind_some, Scalar.correct, Part.some_inj]
  rw [stateZero, same, frame, window_data _ right]
  simp only [asIndexed, pair, lit, fst, snd, constant_value, Digits.pack, Nat.unpair_pair,
    location, Window.place]
  rfl

theorem with_fuel_exact (bs : Bits) (n : Nat) (room : bs.length ≤ 58) :
    let source := normalizingTarget.initial bs
    withFuel.eval (packInput (bs,n)) =
      Part.some (Nat.pair (frame 0 source.state.val (Window.place source.tape 256 128)) n) := by
  rw [withFuel, pair_eval, load_exact bs n room, right_eval]
  simp only [packInput, Nat.unpair_pair, Part.bind_some, Part.map_some]

#print axioms load_exact
#print axioms with_fuel_exact

end Roadmap45.IndexedWindow.L2Input
