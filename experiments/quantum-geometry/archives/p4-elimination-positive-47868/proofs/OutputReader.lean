import SourceReadback
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Rewriting.P4Radix
open TypedSKValueCodec (packRun bitCode)
open Lax51Proofs.RamToTM (bitsValue)
open RandomAccessTape (Window)
open Roadmap45.IndexedTapeBlock (readDigit read_digit_correct)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd lit comp pair sub add
  sub_value add_value choose dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private constant constant_value from SharedROM
open private lessFlag lessFlag_value from PairBoundaryCode

def atOffset (i : Nat) : Scalar :=
  let offset := constant i
  let present := comp lessFlag (pair offset (comp snd lengths))
  dispatch present (lit 0) (comp (readDigit 8) (pair (add index offset) snd))

theorem offset_exact (w : Window) (inv : w.Invariant) (size : w.cells.size = 256)
    (t q i : Nat) :
    Scalar.value (atOffset i) (frame t q w) =
      if i < w.rightLen then (w.read (w.pos+i)).val else 0 := by
  have fit := inv.1.2
  simp only [atOffset, dispatch_value, comp, pair, fst, snd, constant_value, lessFlag_value,
    add_value, lengths, index, frame, location, Nat.unpair_pair, lit]
  by_cases inside : i < w.rightLen
  · have address : w.pos+i < 2^8 := by omega
    have read := read_digit_correct 8 (fun j => (w.read j).val) (w.pos+i) address
    rw [Scalar.correct, Part.some_inj] at read
    simpa only [data, inside, ite_true, one_ne_zero, ite_false] using read
  · simp [inside]

def isEqual (s : Scalar) (n : Nat) : Scalar :=
  choose (add (sub s (lit n)) (sub (lit n) s)) (lit 1) (lit 0)

theorem isEqual_exact (s : Scalar) (n v : Nat) :
    Scalar.value (isEqual s n) v = if Scalar.value s v = n then 1 else 0 := by
  simp only [isEqual, choose, add_value, sub_value, lit]
  split_ifs <;> omega

def readPrefix : Nat → Nat → Scalar
  | 0, i => dispatch (isEqual (atOffset i) 3) (lit 0) (lit 1)
  | n+1, i =>
    let tail := readPrefix n (i+1)
    let digit := atOffset i
    let one := add tail tail
    let two := choose tail (lit 0) (add (lit 1) one)
    dispatch (isEqual digit 1) (dispatch (isEqual digit 2) (lit 0) two) one

def bitWord (b : Bool) : Word := if b then 2 else 1

theorem prefix_exact (w : Window) (inv : w.Invariant) (size : w.cells.size = 256)
    (t q i : Nat) (bits : List Bool)
    (present : i + bits.length < w.rightLen)
    (symbols : ∀ j : Fin bits.length, w.read (w.pos+i+j.val) = bitWord bits[j.val])
    (delimiter : w.read (w.pos+i+bits.length) = 3) :
    Scalar.value (readPrefix bits.length i) (frame t q w) = 2 ^ bits.length + bitsValue bits := by
  induction bits generalizing i with
  | nil =>
    simp only [List.length_nil, Nat.add_zero] at delimiter present
    simp [readPrefix, dispatch_value, isEqual_exact, offset_exact w inv size, present,
      delimiter, lit, bitsValue]
  | cons b bs ih =>
    have first := symbols ⟨0, by simp⟩
    simp only [Nat.add_zero, List.getElem_cons_zero] at first
    have tail := ih (i+1) (by simp only [List.length_cons] at present; omega)
      (fun j => by
        have atJ := symbols ⟨j.val+1, by simp⟩
        simpa [Nat.add_assoc, Nat.add_comm, Nat.add_left_comm] using atJ)
      (by simpa [Nat.add_assoc, Nat.add_comm, Nat.add_left_comm] using delimiter)
    have inside : i < w.rightLen := by simp only [List.length_cons] at present; omega
    cases b <;> simp [readPrefix, dispatch_value, isEqual_exact, offset_exact w inv size, inside,
      first, bitWord, add_value, lit, choose, tail, bitsValue, Nat.bit_val, Nat.pow_succ] <;> omega


/-- A bounded observation of a five-bit answer. The sentinel is zero on
an unfinished frame or a malformed five-bit prefix. For a valid answer,
the original decision tag and complete value are used. -/
def readFive : Scalar :=
  let answer := readPrefix 5 0
  let ok := choose (isEqual tag 5) (isEqual tag 4) (lit 1)
  let result := pair tag (pair (lit 5) (sub answer (lit 32)))
  dispatch ok (lit 0) (dispatch answer (lit 0) result)

def observation : Nat.Partrec.Code := Scalar.code readFive

theorem observation_exact (w : Window) (inv : w.Invariant) (size : w.cells.size = 256)
    (b : Bool) (bits : List Bool) (length : bits.length = 5)
    (present : 5 < w.rightLen)
    (symbols : ∀ j : Fin bits.length, w.read (w.pos+j.val) = bitWord bits[j.val])
    (delimiter : w.read (w.pos+5) = 3) :
    observation.eval (frame (if b then 5 else 4) 0 w) =
      Part.some (packRun (.ok (b,bits))) := by
  have payload := prefix_exact w inv size (if b then 5 else 4) 0 0 bits
    (by simpa [length] using present)
    (by simpa using symbols) (by simpa [length] using delimiter)
  rw [length] at payload
  rw [observation, Scalar.correct, Part.some_inj]
  have ht : Scalar.value tag (frame (if b then 5 else 4) 0 w) = if b then 5 else 4 := by
    simp only [tag, comp, fst, frame, Nat.unpair_pair]
  cases b <;> simp only [Bool.false_eq_true, ite_false, ite_true] at payload ht
  all_goals simp [readFive, dispatch_value, isEqual_exact, choose, sub_value, pair, lit,
    ht, payload, packRun, TypedSKValueCodec.packRunFrame, TypedSKValueCodec.runFields,
    bitCode, length]

theorem observation_live (q : Nat) (w : Window) :
    observation.eval (frame 0 q w) = Part.some 0 := by
  rw [observation, Scalar.correct, Part.some_inj]
  simp [readFive, dispatch_value, isEqual_exact, choose, lit, tag, comp, fst, frame, Nat.unpair_pair]

#print axioms prefix_exact
#print axioms observation_exact
#print axioms observation_live
end Roadmap45.IndexedWindow
