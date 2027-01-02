import IndexedReplay
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow

open D5.S0.Computability.WordNetwork
open Roadmap45.RandomAccessTape (Window WindowOutcome)
open Roadmap45.IndexedTapeBlock (writeDigit)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc pred comp pair choose
  from D5.S0.Rewriting.TypedSKRunCode
open private constant constant_value from SharedROM
open private lessFlag lessFlag_value from PairBoundaryCode
open private select select_value route route_value from WideMove03

/-- A header holds the exit tag and state, and the new head and lengths.
Only the routing decision uses the opcode tree. -/
def headerMove (s : Fin 4) (dir : Direction) : Scalar :=
  let header := pair (pair (lit 0) destination) (nextLocation dir)
  let written := pair header (constant (s.val+1))
  let outside := lit (Nat.pair (stop 3).unpair.1 0)
  let within := comp lessFlag (pair index (constant 256))
  let active := choose within outside written
  match dir with
  | .left => choose index outside active
  | _ => active

def headerAction (op : Nat) : Scalar :=
  let s : Fin 4 := ⟨op%4, Nat.mod_lt _ (by decide)⟩
  if op < 12 then headerMove s (if op < 4 then .stay else if op < 8 then .left else .right)
  else if op < 14 then
    pair (pair (lit (Nat.pair (if op = 13 then 5 else 4) 0)) (comp snd fst)) (lit 5)
  else lit (Nat.pair (stop (if op = 14 then 1 else 2)).unpair.1 0)

def selectHeader : Scalar := comp (select 4 0 opcode headerAction) (pair fst (lit 0))

/-- Action 0 clears the track, 5 preserves the track and 1..4 write one symbol.
The address is still the old head, even when the header already names its successor. -/
def payload : Scalar :=
  let action := comp snd (comp fst fst)
  let address := comp snd fst
  let write := comp (writeDigit 8) (pair (pair address (comp pred action)) snd)
  let keep := comp lessFlag (pair action (lit 5))
  choose action (lit 0) (choose keep snd write)

def splitExecute : Scalar :=
  let header := pair (pair selectHeader index) snd
  comp (pair (comp fst (comp fst fst)) payload) header

theorem selected_header (q op : Nat) (w : Window) (valid : op < 16) :
    Scalar.value selectHeader (prepared (Nat.pair q op) w) =
      Scalar.value (headerAction op) (Nat.pair (Nat.pair (Nat.pair q op) (location w)) 0) := by
  simp only [selectHeader, comp, pair, prepared, fst, lit, Nat.unpair_pair]
  have current : Scalar.value opcode (Nat.pair (Nat.pair (Nat.pair q op) (location w)) 0) = op := by
    simp only [opcode, instruction, comp, fst, snd, Nat.unpair_pair]
  rw [select_value _ _ _ _ _ (Nat.zero_le _) (by rw [current, Nat.zero_add]; omega), current]

theorem payload_write (header address value : Nat) (w : Window) (small : value < 4) :
    Scalar.value payload (Nat.pair (Nat.pair (Nat.pair header (value+1)) address) (data w)) =
      Scalar.value (writeDigit 8) (Nat.pair (Nat.pair address value) (data w)) := by
  simp only [payload, choose, comp, pair, fst, snd, lit, Nat.unpair_pair, lessFlag_value, pred]
  simp only [ite_eq_left (show value+1 < 5 by omega), one_ne_zero, Nat.succ_ne_zero, ite_false, Nat.add_sub_cancel]

theorem payload_clear (header address value : Nat) :
    Scalar.value payload (Nat.pair (Nat.pair (Nat.pair header 0) address) value) = 0 := by
  simp only [payload, choose, comp, fst, snd, lit, Nat.unpair_pair, ite_true]

theorem payload_keep (header address value : Nat) :
    Scalar.value payload (Nat.pair (Nat.pair (Nat.pair header 5) address) value) = value := by
  simp only [payload, choose, comp, pair, fst, snd, lit, Nat.unpair_pair, lessFlag_value]
  simp

theorem project_header (q op : Nat) (w : Window) (valid : op < 16) :
    let h := Scalar.value (headerAction op) (Nat.pair (Nat.pair (Nat.pair q op) (location w)) 0)
    Scalar.value splitExecute (prepared (Nat.pair q op) w) =
      Nat.pair h.unpair.1 (Scalar.value payload (Nat.pair (Nat.pair h w.pos) (data w))) := by
  intro h
  have pos : Scalar.value index (prepared (Nat.pair q op) w) = w.pos := by
    simp only [index, comp, prepared, location, fst, snd, Nat.unpair_pair]
  simp only [splitExecute, comp, pair, selected_header q op w valid, pos]
  simp only [prepared, snd, fst, Nat.unpair_pair]
  rfl

private theorem header_move_exact (q op : Nat) (w : Window) (s : Fin 4) (dir : Direction)
    (size : w.cells.size = 256) :
    Scalar.value (headerMove s dir) (Nat.pair (Nat.pair (Nat.pair q op) (location w)) 0) =
      if w.Room dir then Nat.pair (Nat.pair (Nat.pair 0 q) (location (w.move s dir))) (s.val+1)
      else Nat.pair (stop 3).unpair.1 0 := by
  have sameLocation :
      Scalar.value (nextLocation dir) (Nat.pair (Nat.pair (Nat.pair q op) (location w)) 0) =
        location (w.move s dir) := by
    cases dir <;> simp only [nextLocation, leftSize, rightSize, explicitRight, location,
      lengths, index, comp, pair, fst, snd, lit, pred, inc, choose, Nat.unpair_pair, Window.move]
    all_goals cases w.rightLen <;> simp
  simp only [location] at sameLocation
  cases dir <;> simp only [headerMove, choose, pair, sameLocation, comp, destination, instruction,
    index, fst, snd, lit, Nat.unpair_pair, constant_value, lessFlag_value, Window.Room, size, location]
  all_goals
    by_cases inside : w.pos < 256
    · simp only [inside, ite_true, one_ne_zero, ite_false]
      try simp only [and_true, Nat.pos_iff_ne_zero, Ne, ite_not]
    · simp only [inside, ite_false, ite_true]
      try simp only [and_false, ite_false, ite_self]

theorem split_move (q op : Nat) (w : Window) (s : Fin 4) (dir : Direction)
    (size : w.cells.size = 256) (valid : op < 16) (action : headerAction op = headerMove s dir) :
    Scalar.value splitExecute (prepared (Nat.pair q op) w) =
      if w.Room dir then frame 0 q (w.move s dir) else stop 3 := by
  rw [project_header q op w valid, action, header_move_exact q op w s dir size]
  by_cases room : w.Room dir
  · have head : w.pos < w.cells.size := by
      cases dir <;> simp only [Window.Room] at room
      · exact room
      · exact room.2
      · exact room
    rw [ite_eq_left room, payload_write _ _ _ _ s.isLt, write_exact w s dir head size]
    simp only [frame, Nat.unpair_pair, room, ite_true]
  · rw [ite_eq_right room, payload_clear, Nat.unpair_pair]
    simp only [stop, Nat.unpair_pair, room, ite_false]

#print axioms split_move
end Roadmap45.IndexedWindow
