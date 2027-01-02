import IndexedStep
import TraceSemantics
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow

open D5.S0.Computability.WordNetwork
open Roadmap45.RandomAccessTape (Window WindowOutcome IndexedAdvances)
open private Scalar Scalar.code Scalar.value Scalar.correct repeatStep comp fst from D5.S0.Rewriting.TypedSKRunCode

def replay (net : Program 4008) : Nat.Partrec.Code :=
  Scalar.code (repeatStep (advance net))

theorem keeps_width {net : Program 4008} {q q' : Word} {w w' : Window}
    (active : Roadmap45.RandomAccessTape.tick net q w = .next q' w') :
    w'.cells.size = w.cells.size := by
  obtain ⟨hq,hs,s,d,next,rowEq,room⟩ := Roadmap45.RandomAccessTape.next_ready active
  simp only [Roadmap45.RandomAccessTape.tick, dite_eq_left hq, dite_eq_left hs, rowEq,
    ite_eq_left room] at active
  cases active
  exact Window.capacity_exact w s d

theorem advance_exact {net : Program 4008} {q last : Word} {w final : Window} {n : Nat}
    (trace : IndexedAdvances net n q w last final) (inv : w.Invariant)
    (size : w.cells.size = 256) :
    ((Scalar.value (advance net))^[n]) (frame 0 q.val w) = frame 0 last.val final ∧
      final.Invariant ∧ final.cells.size = 256 := by
  induction trace with
  | zero q w => exact ⟨Function.iterate_zero_apply _ _, inv, size⟩
  | @more n q q' last w w' final first rest ih =>
    have exactStep := step_exact net q w inv size
    rw [step, Scalar.correct, Part.some_inj, first, encode] at exactStep
    have nextInv := (IndexedAdvances.exact
      (IndexedAdvances.more first (IndexedAdvances.zero q' w')) inv).2
    have nextSize := (keeps_width first).trans size
    rw [Function.iterate_succ_apply, exactStep]
    exact ih nextInv nextSize

theorem replay_exact {net : Program 4008} {q last : Word} {w final : Window} {n : Nat}
    (trace : IndexedAdvances net n q w last final) (inv : w.Invariant)
    (size : w.cells.size = 256) :
    (replay net).eval (Nat.pair (frame 0 q.val w) n) = Part.some (frame 0 last.val final) := by
  rw [replay, Scalar.correct, Part.some_inj]
  simp only [repeatStep, Nat.unpair_pair]
  exact (advance_exact trace inv size).1

theorem replay_halt {net : Program 4008} {q last : Word} {w final : Window} {n : Nat}
    (trace : IndexedAdvances net n q w last final) (inv : w.Invariant)
    (size : w.cells.size = 256) (b : Bool)
    (halt : Roadmap45.RandomAccessTape.tick net last final = .halt b final)
    (extra : Nat) :
    (replay net).eval (Nat.pair (frame 0 q.val w) (n+1+extra)) =
      Part.some (frame (if b then 5 else 4) 0 final) := by
  obtain ⟨endState, endInv, endSize⟩ := advance_exact trace inv size
  have exactStep := step_exact net last final endInv endSize
  rw [step, Scalar.correct, Part.some_inj, halt, encode] at exactStep
  have latch : Scalar.value tag (frame (if b then 5 else 4) 0 final) ≠ 0 := by
    cases b <;> simp [tag, frame, comp,
      fst]
  have stable := stopped_exact net _ latch
  rw [step, Scalar.correct, Part.some_inj] at stable
  rw [replay, Scalar.correct, Part.some_inj]
  simp only [repeatStep, Nat.unpair_pair]
  induction extra with
  | zero =>
    rw [Nat.add_zero, Function.iterate_succ_apply', endState, exactStep]
  | succ k ih =>
    rw [Nat.add_succ, Function.iterate_succ_apply', ih, stable]

#print axioms replay_exact
#print axioms replay_halt
end Roadmap45.IndexedWindow
