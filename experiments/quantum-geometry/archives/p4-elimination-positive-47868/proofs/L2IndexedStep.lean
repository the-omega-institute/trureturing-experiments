import L2IndexedROM
import L2IndexedInput
import SplitStep

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.L2

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (normalizingTarget)
open Roadmap45.RandomAccessTape (Window WindowOutcome)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit comp pair
  from D5.S0.Rewriting.TypedSKRunCode
open private route route_value from WideMove03

private def command (p : Program 3596) : Scalar :=
  comp (selector p) (pair state scan)

private def front (p : Program 3596) : Scalar :=
  pair (pair (command p) (comp snd fst)) snd

private theorem front_exact (p : Program 3596) (q : Word) (w : Window)
    (inv : w.Invariant) (size : w.cells.size = 256) :
    Scalar.value (front p) (frame 0 q.val w) = prepared (row p q w.scan) w := by
  have scanned := scan_exact q.val w inv size
  simp only [front, command, prepared, pair, comp, scanned]
  simp only [state, comp, fst, snd, frame, Nat.unpair_pair]
  rw [selector_exact]

private def result (p : Program 3596) (w : Window) : Instruction 3596 → WindowOutcome
  | .halt b => .halt b w
  | .move s d q =>
    if w.Room d then .next ⟨q.val, Nat.lt_of_lt_of_le q.isLt p.fits⟩ (w.move s d)
    else .outsideWindow

private theorem execute_row (p : Program 3596) (w : Window) (size : w.cells.size = 256)
    (instr : Instruction 3596) :
    let words := instr.toWords p.fits
    Scalar.value splitExecute (prepared (Nat.pair words.1.val words.2.val) w) =
      encode (result p w instr) := by
  intro words
  have valid : words.2.val < 16 := by
    cases instr with
    | halt b => cases b <;> simp [words, Instruction.toWords]
    | move s dir q =>
      have small := s.isLt
      cases dir <;> simp only [words, Instruction.toWords, Fin.val_castLE] <;> omega
  rw [split_same _ _ w size valid, selected _ _ w valid]
  cases instr with
  | halt b =>
    cases b <;> simp [words, Instruction.toWords, operation, result, encode, frame, prepared,
      pair, comp, fst, snd, lit]
  | move s dir q =>
    have small := s.isLt
    change _ = encode (if w.Room dir then
      .next ⟨q.val, Nat.lt_of_lt_of_le q.isLt p.fits⟩ (w.move s dir) else .outsideWindow)
    cases dir <;> simp only [words, Instruction.toWords, Fin.val_castLE, operation]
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

private theorem execute_exact (p : Program 3596) (q : Word) (w : Window)
    (size : w.cells.size = 256) :
    Scalar.value splitExecute (prepared (row p q w.scan) w) =
      encode (Roadmap45.RandomAccessTape.IndexedProgram.tick p q w) := by
  unfold row Roadmap45.RandomAccessTape.IndexedProgram.tick
  by_cases hq : q.val < 3596
  · rw [dite_eq_left hq, dite_eq_left hq]
    by_cases hs : w.scan.val < 4
    · rw [dite_eq_left hs, dite_eq_left hs]
      simp only [Program.wordTable, Vector.getElem_map]
      rw [execute_row p w size]
      cases p.rom[q.val][w.scan.val] <;> rfl
    · rw [dite_eq_right hs, dite_eq_right hs, split_same _ _ w size (by decide),
        selected _ _ _ (by decide)]
      simp only [operation, encode, lit]
      rfl
  · rw [dite_eq_right hq, dite_eq_right hq, split_same _ _ w size (by decide),
      selected _ _ _ (by decide)]
    simp only [operation, encode, lit]
    rfl

private def advance (p : Program 3596) : Scalar :=
  route tag (comp splitExecute (front p)) arg

def step (p : Program 3596) : Nat.Partrec.Code := Scalar.code (advance p)

/-- Sound for every invariant 256-cell window, including exact source
faults, both terminal bits, and a capacity failure on a live move. -/
theorem step_exact (p : Program 3596) (q : Word) (w : Window)
    (inv : w.Invariant) (size : w.cells.size = 256) :
    (step p).eval (frame 0 q.val w) =
      Part.some (encode (Roadmap45.RandomAccessTape.IndexedProgram.tick p q w)) := by
  have active : Scalar.value tag (frame 0 q.val w) = 0 := by
    simp only [tag, comp, frame, fst, Nat.unpair_pair]
  rw [step, Scalar.correct, advance, route_value, ite_eq_left active]
  simp only [comp, front_exact _ _ _ inv size, execute_exact _ _ _ size]

def normalStep : Nat.Partrec.Code := step normalizingTarget.program

theorem normal_step_exact (q : Word) (w : Window) (inv : w.Invariant)
    (size : w.cells.size = 256) :
    normalStep.eval (frame 0 q.val w) =
      Part.some (encode
        (Roadmap45.RandomAccessTape.IndexedProgram.tick normalizingTarget.program q w)) :=
  step_exact normalizingTarget.program q w inv size

#print axioms step_exact
#print axioms normal_step_exact

end Roadmap45.IndexedWindow.L2
