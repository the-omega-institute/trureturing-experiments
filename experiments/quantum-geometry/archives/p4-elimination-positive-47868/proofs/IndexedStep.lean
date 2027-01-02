import IndexedMove
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow

open D5.S0.Computability.WordNetwork
open Roadmap45.RandomAccessTape (Window WindowOutcome)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit comp pair
  from D5.S0.Rewriting.TypedSKRunCode
open private route route_value from WideMove03

def result (net : Program 4008) (w : Window) : Instruction 4008 → WindowOutcome
  | .halt b => .halt b w
  | .move s d q =>
    if w.Room d then .next ⟨q.val, Nat.lt_of_lt_of_le q.isLt net.fits⟩ (w.move s d)
    else .outsideWindow

theorem execute_row (net : Program 4008) (w : Window) (size : w.cells.size = 256)
    (instr : Instruction 4008) :
    let row := instr.toWords net.fits
    Scalar.value execute (prepared (Nat.pair row.1.val row.2.val) w) =
      encode (result net w instr) := by
  intro row
  have valid : row.2.val < 16 := by
    cases instr with
    | halt b => cases b <;> simp [row, Instruction.toWords]
    | move s dir q =>
      have small := s.isLt
      cases dir <;> simp only [row, Instruction.toWords, Fin.val_castLE] <;> omega
  rw [selected _ _ _ valid]
  cases instr with
  | halt b =>
    cases b <;> simp [row, Instruction.toWords, operation, result, encode, frame, prepared,
      pair, comp, fst, snd, lit]
  | move s dir q =>
    have small := s.isLt
    change _ = encode (if w.Room dir then
      .next ⟨q.val, Nat.lt_of_lt_of_le q.isLt net.fits⟩ (w.move s dir) else .outsideWindow)
    cases dir <;> simp only [row, Instruction.toWords, Fin.val_castLE, operation]
    · rw [ite_eq_left (by omega), ite_eq_left small, show (⟨s.val%4,_⟩ : Fin 4) = s from
        Fin.ext (Nat.mod_eq_of_lt small)]
      rw [move_exact _ _ _ _ _ size]
      split <;> rfl
    · rw [ite_eq_left (by omega), ite_eq_right (by omega), ite_eq_left (by omega),
        show (⟨(4+s.val)%4,_⟩ : Fin 4) = s from Fin.ext (by change (4+s.val)%4 = s.val; omega)]
      rw [move_exact _ _ _ _ _ size]
      split <;> rfl
    · rw [ite_eq_left (by omega), ite_eq_right (by omega), ite_eq_right (by omega),
        show (⟨(8+s.val)%4,_⟩ : Fin 4) = s from Fin.ext (by change (8+s.val)%4 = s.val; omega)]
      rw [move_exact _ _ _ _ _ size]
      split <;> rfl

theorem execute_exact (net : Program 4008) (q : Word) (w : Window) (size : w.cells.size = 256) :
    Scalar.value execute (prepared (row net q w.scan) w) =
      encode (Roadmap45.RandomAccessTape.tick net q w) := by
  unfold row Roadmap45.RandomAccessTape.tick
  by_cases hq : q.val < 4008
  · rw [dite_eq_left hq, dite_eq_left hq]
    by_cases hs : w.scan.val < 4
    · rw [dite_eq_left hs, dite_eq_left hs]
      simp only [Program.wordTable, Vector.getElem_map]
      rw [execute_row net w size]
      cases net.rom[q.val][w.scan.val] <;> rfl
    · rw [dite_eq_right hs, dite_eq_right hs, selected _ _ _ (by decide)]
      simp only [operation, encode, lit]
      rfl
  · rw [dite_eq_right hq, dite_eq_right hq, selected _ _ _ (by decide)]
    simp only [operation, encode, lit]
    rfl

def advance (net : Program 4008) : Scalar :=
  route tag (comp execute (front net)) arg

def step (net : Program 4008) : Nat.Partrec.Code := Scalar.code (advance net)

theorem step_exact (net : Program 4008) (q : Word) (w : Window)
    (inv : w.Invariant) (size : w.cells.size = 256) :
    (step net).eval (frame 0 q.val w) = Part.some (encode (Roadmap45.RandomAccessTape.tick net q w)) := by
  have active : Scalar.value tag (frame 0 q.val w) = 0 := by
    simp only [tag, comp, frame, fst, Nat.unpair_pair]
  rw [step, Scalar.correct, advance, route_value, active, if_pos rfl]
  simp only [comp, front_exact _ _ _ inv size, execute_exact _ _ _ size]

theorem stopped_exact (net : Program 4008) (x : Nat) (ended : Scalar.value tag x ≠ 0) :
    (step net).eval x = Part.some x := by
  rw [step, Scalar.correct, advance, route_value, if_neg ended]
  rfl

#print axioms step_exact
#print axioms stopped_exact
end Roadmap45.IndexedWindow
