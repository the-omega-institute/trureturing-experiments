import IndexedTapeBlock
import WindowLoad
import WideMove03
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.P4Radix
open Roadmap45.RandomAccessTape (Window WindowOutcome)
open Roadmap45.IndexedTapeBlock (readDigit writeDigit changedDigit)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc pred comp pair
  choose dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private constant constant_value from SharedROM
open private lessFlag lessFlag_value from PairBoundaryCode
open private select select_value route route_value from WideMove03

def data (w : Window) : Nat := Digits.block 8 (fun i => (w.read i).val)
def location (w : Window) : Nat := Nat.pair w.pos (Nat.pair w.leftLen w.rightLen)
def frame (tag q : Nat) (w : Window) : Nat :=
  Nat.pair (Nat.pair (Nat.pair tag q) (location w)) (data w)
def stop (tag : Nat) : Nat := Nat.pair (Nat.pair (Nat.pair tag 0) 0) 0

def encode : WindowOutcome → Nat
  | .next q w => frame 0 q.val w
  | .halt b w => frame (if b then 5 else 4) 0 w
  | .invalid .state => stop 1
  | .invalid .symbol => stop 2
  | .outsideWindow => stop 3

def index : Scalar := comp fst (comp snd fst)
def lengths : Scalar := comp snd (comp snd fst)
def state : Scalar := comp snd (comp fst fst)
def tag : Scalar := comp fst (comp fst fst)

def scan : Scalar :=
  choose (comp snd lengths) (lit 0) (comp (readDigit 8) (pair index snd))

theorem scan_exact (q : Nat) (w : Window) (inv : w.Invariant) (size : w.cells.size = 256) :
    Scalar.value scan (frame 0 q w) = w.scan.val := by
  have fit := inv.1.2
  simp only [scan, choose, lengths, index, frame, location, comp, pair, fst, snd, lit,
    Nat.unpair_pair, Window.scan]
  by_cases empty : w.rightLen = 0
  · simp only [empty, ite_true]
    rfl
  · simp only [empty, ite_false]
    have inside : w.pos < 2^8 := by omega
    have read := Roadmap45.IndexedTapeBlock.read_digit_correct 8 (fun i => (w.read i).val) w.pos inside
    rw [Scalar.correct, Part.some_inj] at read
    exact read

theorem write_exact (w : Window) (s : Fin 4) (dir : Direction)
    (head : w.pos < w.cells.size) (size : w.cells.size = 256) :
    Scalar.value (writeDigit 8) (Nat.pair (Nat.pair w.pos s.val) (data w)) =
      data (w.move s dir) := by
  have inside : w.pos < 2^8 := by omega
  have write := Roadmap45.IndexedTapeBlock.write_digit_correct 8
    (fun i => (w.read i).val) w.pos s.val inside
  rw [Scalar.correct, Part.some_inj] at write
  have same : changedDigit (fun i => (w.read i).val) w.pos s.val =
      (fun i => ((w.move s dir).read i).val) := by
    funext i
    rw [Window.read_move _ _ _ _ head]
    by_cases atHead : i = w.pos
    · simp [changedDigit, atHead, Window.symbol]
    · simp [changedDigit, atHead, Ne.symm atHead]
  exact write.trans (congrArg (Digits.block 8) same)

def selector (net : Program 4008) : Scalar :=
  dispatch (comp lessFlag (pair fst (constant 4008))) (lit (Nat.pair 0 14))
    (dispatch (comp lessFlag (pair snd (lit 4))) (lit (Nat.pair 0 15)) (Checker.lookup net))

def command (net : Program 4008) : Scalar :=
  comp (selector net) (pair state scan)

def prepared (cmd : Nat) (w : Window) : Nat :=
  Nat.pair (Nat.pair cmd (location w)) (data w)

def front (net : Program 4008) : Scalar :=
  pair (pair (command net) (comp snd fst)) snd

def row (net : Program 4008) (q s : Word) : Nat :=
  if hq : q.val < 4008 then
    if hs : s.val < 4 then
      let instr := net.wordTable[q.val][s.val]
      Nat.pair instr.1.val instr.2.val
    else Nat.pair 0 15
  else Nat.pair 0 14

theorem selector_exact (net : Program 4008) (q s : Word) :
    Scalar.value (selector net) (Nat.pair q.val s.val) = row net q s := by
  simp only [selector, dispatch_value, comp, pair, fst, snd, Nat.unpair_pair,
    lessFlag_value, constant_value, lit, row]
  by_cases hq : q.val < 4008
  · by_cases hs : s.val < 4
    · simp only [hq, hs, dite_true, ite_true, one_ne_zero, ite_false]
      rw [Checker.lookup_value net ⟨q.val,hq⟩ ⟨s.val,hs⟩]
    · simp only [hq, hs, dite_true, dite_false, ite_true, ite_false, one_ne_zero]
  · simp only [hq, dite_false, ite_false, ite_true]

theorem front_exact (net : Program 4008) (q : Word) (w : Window)
    (inv : w.Invariant) (size : w.cells.size = 256) :
    Scalar.value (front net) (frame 0 q.val w) = prepared (row net q w.scan) w := by
  have scanned := scan_exact q.val w inv size
  simp only [front, command, prepared, pair, comp, scanned]
  simp only [state, comp, fst, snd, frame, Nat.unpair_pair]
  rw [selector_exact]

#print axioms front_exact
#print axioms write_exact
end Roadmap45.IndexedWindow
