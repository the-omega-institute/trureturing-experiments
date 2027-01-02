import SplitExecute
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow

open D5.S0.Computability.WordNetwork
open Roadmap45.RandomAccessTape (Window IndexedAdvances)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit comp pair repeatStep
  from D5.S0.Rewriting.TypedSKRunCode
open private route route_value from WideMove03

theorem split_same (q op : Nat) (w : Window) (size : w.cells.size = 256)
    (valid : op < 16) :
    Scalar.value splitExecute (prepared (Nat.pair q op) w) =
      Scalar.value execute (prepared (Nat.pair q op) w) := by
  rw [selected q op w valid]
  by_cases moveOp : op < 12
  · let s : Fin 4 := ⟨op%4, Nat.mod_lt _ (by decide)⟩
    let dir := if op < 4 then Direction.stay else if op < 8 then Direction.left else Direction.right
    have action : headerAction op = headerMove s dir := by
      simp only [headerAction, moveOp, ite_true, s, dir]
    rw [split_move q op w s dir size valid action]
    simp only [operation, moveOp, ite_true, move_exact q op w s dir size, s, dir]
  · rw [project_header q op w valid]
    simp only [operation, headerAction, moveOp, ite_false]
    by_cases haltOp : op < 14
    · simp only [haltOp, ite_true, pair, lit, comp, prepared, fst, snd, Nat.unpair_pair, payload_keep]
    · simp only [haltOp, ite_false, lit, Nat.unpair_pair, payload_clear, stop]

private theorem opcode_range (net : Program 4008) (q s : Word) :
    (row net q s).unpair.2 < 16 := by
  unfold row
  by_cases hq : q.val < 4008
  · rw [dite_eq_left hq]
    by_cases hs : s.val < 4
    · rw [dite_eq_left hs]
      simp only [Nat.unpair_pair, Program.wordTable, Vector.getElem_map]
      cases net.rom[q.val][s.val] with
      | halt b => cases b <;> simp [Instruction.toWords]
      | move digit dir _ =>
        have bound := digit.isLt
        cases dir <;> simp only [Instruction.toWords, Fin.val_castLE] <;> omega
    · rw [dite_eq_right hs, Nat.unpair_pair]
      decide
  · rw [dite_eq_right hq, Nat.unpair_pair]
    decide

def splitAdvance (net : Program 4008) : Scalar := route tag (comp splitExecute (front net)) arg

def splitStep (net : Program 4008) : Nat.Partrec.Code := Scalar.code (splitAdvance net)

theorem split_step_exact (net : Program 4008) (q : Word) (w : Window)
    (inv : w.Invariant) (size : w.cells.size = 256) :
    (splitStep net).eval (frame 0 q.val w) =
      Part.some (encode (Roadmap45.RandomAccessTape.tick net q w)) := by
  have active : Scalar.value tag (frame 0 q.val w) = 0 := by
    simp only [tag, comp, frame, fst, Nat.unpair_pair]
  rw [splitStep, Scalar.correct, splitAdvance, route_value, ite_eq_left active]
  simp only [comp, front_exact _ _ _ inv size]
  rw [← execute_exact net q w size]
  have valid := opcode_range net q w.scan
  obtain ⟨next,op,eq⟩ : ∃ next op, Nat.pair next op = row net q w.scan :=
    ⟨_,_,Nat.pair_unpair _⟩
  rw [← eq, Nat.unpair_pair] at valid
  rw [← eq, split_same next op w size valid]

def splitReplay (net : Program 4008) : Nat.Partrec.Code :=
  Scalar.code (repeatStep (splitAdvance net))

theorem split_replay_exact {net : Program 4008} {q last : Word} {w final : Window} {n : Nat}
    (trace : IndexedAdvances net n q w last final) (inv : w.Invariant)
    (size : w.cells.size = 256) :
    (splitReplay net).eval (Nat.pair (frame 0 q.val w) n) = Part.some (frame 0 last.val final) := by
  rw [splitReplay, Scalar.correct, Part.some_inj]
  simp only [repeatStep, Nat.unpair_pair]
  induction trace with
  | zero q w => exact Function.iterate_zero_apply _ _
  | @more n q q' last w w' final first rest ih =>
    have exactStep := split_step_exact net q w inv size
    rw [splitStep, Scalar.correct, Part.some_inj, first, encode] at exactStep
    have nextInv := (IndexedAdvances.exact
      (IndexedAdvances.more first (IndexedAdvances.zero q' w')) inv).2
    rw [Function.iterate_succ_apply, exactStep]
    exact ih nextInv ((keeps_width first).trans size)

#print axioms split_step_exact
#print axioms split_replay_exact
end Roadmap45.IndexedWindow
