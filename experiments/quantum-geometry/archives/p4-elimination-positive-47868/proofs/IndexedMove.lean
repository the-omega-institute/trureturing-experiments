import IndexedWindow
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow

open D5.S0.Computability.WordNetwork
open Roadmap45.RandomAccessTape (Window WindowOutcome)
open Roadmap45.IndexedTapeBlock (writeDigit)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc pred comp pair
  choose from D5.S0.Rewriting.TypedSKRunCode
open private constant constant_value from SharedROM
open private lessFlag lessFlag_value from PairBoundaryCode
open private select select_value route route_value from WideMove03

def instruction : Scalar := comp fst fst
def opcode : Scalar := comp snd instruction
def destination : Scalar := comp fst instruction
def leftSize : Scalar := comp fst lengths
def rightSize : Scalar := comp snd lengths
def explicitRight : Scalar := choose rightSize (lit 1) rightSize

def nextLocation : Direction → Scalar
  | .stay => pair index (pair leftSize explicitRight)
  | .left => pair (comp pred index) (pair (comp pred leftSize) (comp inc explicitRight))
  | .right => pair (comp inc index) (pair (comp inc leftSize) (comp pred rightSize))

theorem next_location_exact (cmd : Nat) (w : Window) (s : Fin 4) (dir : Direction) :
    Scalar.value (nextLocation dir) (prepared cmd w) = location (w.move s dir) := by
  cases dir <;> simp only [nextLocation, leftSize, rightSize, explicitRight, location, prepared,
    lengths, index, comp, pair, fst, snd, lit, pred, inc, choose, Nat.unpair_pair, Window.move]
  all_goals cases w.rightLen <;> simp

def update (s : Fin 4) (dir : Direction) : Scalar :=
  let write := comp (writeDigit 8) (pair (pair index (lit s.val)) snd)
  pair (pair (pair (lit 0) destination) (nextLocation dir)) write

theorem update_exact (q op : Nat) (w : Window) (s : Fin 4) (dir : Direction)
    (head : w.pos < w.cells.size) (size : w.cells.size = 256) :
    Scalar.value (update s dir) (prepared (Nat.pair q op) w) = frame 0 q (w.move s dir) := by
  have locationStep := next_location_exact (Nat.pair q op) w s dir
  simp only [update, pair, comp, locationStep]
  simp only [frame, destination, instruction, index, prepared, comp,
    location, fst, snd, lit, Nat.unpair_pair]
  rw [write_exact w s dir head size]

def move (s : Fin 4) (dir : Direction) : Scalar :=
  let within := comp lessFlag (pair index (constant 256))
  let step := choose within (lit (stop 3)) (update s dir)
  match dir with
  | .left => choose index (lit (stop 3)) step
  | _ => step

theorem move_exact (q op : Nat) (w : Window) (s : Fin 4) (dir : Direction)
    (size : w.cells.size = 256) :
    Scalar.value (move s dir) (prepared (Nat.pair q op) w) =
      if w.Room dir then frame 0 q (w.move s dir) else stop 3 := by
  have pos : Scalar.value index (prepared (Nat.pair q op) w) = w.pos := by
    simp only [index, comp, prepared, location, fst, snd, Nat.unpair_pair]
  have guard : Scalar.value (comp lessFlag (pair index (constant 256)))
      (prepared (Nat.pair q op) w) = if w.pos < 256 then 1 else 0 := by
    simp only [comp, pair, constant_value, pos, lessFlag_value]
  cases dir <;> simp only [move, choose, guard, pos, lit, Window.Room, size]
  all_goals
    by_cases inside : w.pos < 256
    · have head : w.pos < w.cells.size := by omega
      simp only [inside, ite_true, one_ne_zero, ite_false]
      rw [update_exact q op w s _ head size]
      try simp only [and_true, Nat.pos_iff_ne_zero, Ne, ite_not]
    · simp only [inside, ite_false, ite_true]
      try simp only [and_false, if_false, ite_self]

def operation (op : Nat) : Scalar :=
  let s : Fin 4 := ⟨op%4, Nat.mod_lt _ (by decide)⟩
  if op < 12 then move s (if op < 4 then .stay else if op < 8 then .left else .right)
  else if op < 14 then
    pair (pair (lit (Nat.pair (if op = 13 then 5 else 4) 0)) (comp snd fst)) snd
  else lit (stop (if op = 14 then 1 else 2))

def execute : Scalar := select 4 0 opcode operation

theorem selected (q op : Nat) (w : Window) (valid : op < 16) :
    Scalar.value execute (prepared (Nat.pair q op) w) =
      Scalar.value (operation op) (prepared (Nat.pair q op) w) := by
  have current : Scalar.value opcode (prepared (Nat.pair q op) w) = op := by
    simp only [opcode, instruction, comp, prepared, fst, snd, Nat.unpair_pair]
  rw [execute, select_value _ _ _ _ _ (Nat.zero_le _) (by rw [current, Nat.zero_add]; omega)]
  rw [current]

#print axioms move_exact
#print axioms selected
end Roadmap45.IndexedWindow
