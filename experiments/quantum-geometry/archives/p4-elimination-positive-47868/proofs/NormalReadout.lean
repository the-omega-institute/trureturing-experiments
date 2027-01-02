import OutputReader
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.NormalReadout

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Rewriting.P4Radix
open TypedSKValueCodec (bitCode)
open Roadmap45.RandomAccessTape (Window)
open Roadmap45.IndexedTapeBlock (readDigit read_digit_correct)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd lit comp pair
  choose add add_value comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode
open private constant constant_value from SharedROM
open private lessFlag lessFlag_value equalFlag equalFlag_value from PairBoundaryCode

def paintInput : Nat.Partrec.Code := .comp (.comp .right .right) (ImportWord.loader 6)

def originalBlock (bs : List Bool) : Nat :=
  Digits.block 6 (Digits.digit (initial Six.table bs).tape.right)

def checkIn (bs : List Bool) (w : Window) (t : Nat) : Nat :=
  Nat.pair (Nat.pair (bitCode bs) (originalBlock bs)) (frame t 0 w)

def relative (i : Nat) : Scalar :=
  comp (readDigit 8) (pair (add (comp index snd) (constant i)) (comp snd snd))

def original (i : Nat) : Scalar :=
  comp (readDigit 6) (pair (constant i) (comp snd fst))

def agrees (i : Nat) : Scalar := comp equalFlag (pair (relative i) (original i))

def prefixMatches : Nat → Scalar
  | 0 => lit 1
  | n+1 => choose (agrees n) (lit 0) (prefixMatches n)

def guard (n : Nat) : Scalar :=
  let stop := isEqual (comp tag snd) 5
  let width := isEqual (comp fst (comp fst fst)) n
  let enough := comp lessFlag (pair (constant n) (comp snd (comp lengths snd)))
  let separator := isEqual (relative n) 3
  choose stop (lit 0) (choose width (lit 0)
    (choose enough (lit 0) (choose separator (lit 0) (prefixMatches n))))

/-- Verify the entire represented sequence before returning the input's
numeric encoding. This is a diagnostic of identity normal forms only. -/
def normal (n : Nat) : Scalar :=
  choose (guard n) (lit 0) (pair (lit 5) (comp fst fst))

def output (n : Nat) : Nat.Partrec.Code := .comp (Scalar.code (normal n))
  (.pair (.pair .left (.comp paintInput .left)) .right)

theorem painted (bs : List Bool) (h : bs.length ≤ 64) :
    paintInput.eval (bitCode bs) = Part.some (originalBlock bs) := by
  rw [paintInput, comp_eval, ImportWord.loader_exact 6 bs h, Part.bind_some, comp_eval,
    right_eval, Part.bind_some, right_eval]
  simp only [Six.start, Six.frame, Digits.pack, Nat.unpair_pair, originalBlock]

theorem relative_exact (bs : List Bool) (w : Window) (t i : Nat) (within : w.pos+i < 256) :
    Scalar.value (relative i) (checkIn bs w t) = (w.read (w.pos+i)).val := by
  have read := read_digit_correct 8 (fun j => (w.read j).val) (w.pos+i) within
  rw [Scalar.correct, Part.some_inj] at read
  simpa only [relative, comp, add_value, pair, checkIn, index, frame, location, data, fst, snd,
    Nat.unpair_pair, constant_value] using read

theorem original_exact (bs : List Bool) (w : Window) (t i : Nat) (within : i < 64) :
    Scalar.value (original i) (checkIn bs w t) = Digits.digit (initial Six.table bs).tape.right i := by
  have read := read_digit_correct 6 (Digits.digit (initial Six.table bs).tape.right) i within
  rw [Scalar.correct, Part.some_inj] at read
  simpa only [original, comp, pair, checkIn, fst, snd, Nat.unpair_pair, constant_value, originalBlock] using read

theorem comparisons (bs : List Bool) (w : Window) (t n : Nat) (within : w.pos+n ≤ 256)
    (bound : n ≤ 64) :
    Scalar.value (prefixMatches n) (checkIn bs w t) = 1 ↔
      ∀ i < n, (w.read (w.pos+i)).val = Digits.digit (initial Six.table bs).tape.right i := by
  induction n with
  | zero => simp [prefixMatches,lit]
  | succ n ih =>
    have last : Scalar.value (agrees n) (checkIn bs w t) =
        if (w.read (w.pos+n)).val = Digits.digit (initial Six.table bs).tape.right n then 1 else 0 := by
      simp only [agrees, comp, pair, equalFlag_value, relative_exact bs w t n (by omega),
        original_exact bs w t n (by omega)]
    simp only [prefixMatches, choose, last, lit]
    by_cases equal : (w.read (w.pos+n)).val = Digits.digit (initial Six.table bs).tape.right n
    · simp only [equal, ite_true, one_ne_zero, ite_false, ih (by omega) (by omega)]
      exact ⟨fun h i hi => (Nat.lt_or_eq_of_le (Nat.le_of_lt_succ hi)).elim (h i) (fun eq => eq ▸ equal),
        fun h i hi => h i (by omega)⟩
    · simp only [equal, ite_false, ite_true, zero_ne_one, false_iff]
      exact fun h => equal (h n (by omega))

theorem identity_result (bs : List Bool) (w : Window) (inv : w.Invariant) (size : w.cells.size = 256)
    (bounded : bs.length ≤ 64) (present : bs.length < w.rightLen)
    (prefixEq : ∀ i < bs.length, (w.read (w.pos+i)).val = Digits.digit (initial Six.table bs).tape.right i)
    (delimiter : w.read (w.pos+bs.length) = 3) :
    (output bs.length).eval (Nat.pair (bitCode bs) (frame 5 0 w)) =
      Part.some (Nat.pair 5 (bitCode bs)) := by
  have high := inv.1.2
  let x := checkIn bs w 5
  have trust : Scalar.value (prefixMatches bs.length) x = 1 :=
    (comparisons bs w 5 bs.length (by omega) bounded).mpr prefixEq
  have done : Scalar.value (guard bs.length) x = 1 := by
    have sep : Scalar.value (relative bs.length) x = 3 := (relative_exact bs w 5 bs.length (by omega)).trans (congrArg Fin.val delimiter)
    simp only [guard, choose, isEqual_exact, sep, trust]
    simp [x, checkIn, tag, comp, pair, fst, snd, frame, location, lengths, bitCode,
      constant_value, lessFlag_value, present]
  simp only [output, comp_eval, pair_eval, left_eval, right_eval, Nat.unpair_pair, Part.bind_some,
    painted bs bounded, Part.map_some, Scalar.correct]
  change Part.some (Scalar.value (normal bs.length) x) = _
  simp only [normal, choose, done, one_ne_zero, ite_false]
  simp only [pair, lit, comp, fst, x, checkIn, Nat.unpair_pair]

#print axioms comparisons
#print axioms identity_result
end Roadmap45.IndexedWindow.NormalReadout
