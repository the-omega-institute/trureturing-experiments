import L2Replay
import L2StepHit
import L2Bounds

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.L2

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (normalizingTarget)
open D5.S0.Rewriting.TypedSKCodec (Bits)
open Roadmap45.RandomAccessTape (Window agreeing)
open private Roadmap45.IndexedWindow.L2.next_width Roadmap45.IndexedWindow.L2.initial_facts from L2Replay
open private Roadmap45.IndexedWindow.L2Input.initial_cell_four from L2Bounds

/-- Explicitly retain the finite-window and alphabet facts across one live
move of the original 3596-state table. -/
theorem live_preserves {p : Program 3596} {q q' : Word} {w w' : Window}
    (one : RandomAccessTape.IndexedProgram.tick p q w = .next q' w')
    (inv : w.Invariant) (size : w.cells.size = 256) (alphabet : Alphabet w) :
    w'.Invariant ∧ w'.cells.size = 256 ∧ Alphabet w' := by
  have original := RandomAccessTape.IndexedProgram.tick_exact p q w inv
  simp only [one, agreeing] at original
  refine ⟨original.2, (Roadmap45.IndexedWindow.L2.next_width one).trans size, ?_⟩
  by_cases hq : q.val < 3596
  · by_cases hs : w.scan.val < 4
    · simp only [RandomAccessTape.IndexedProgram.tick, dite_eq_left hq, dite_eq_left hs] at one
      cases h : p.rom[q.val][w.scan.val] with
      | halt b => rw [h] at one; cases one
      | move s d next =>
        rw [h] at one
        dsimp only at one
        by_cases room : w.Room d
        · rw [ite_eq_left room] at one
          cases one
          exact alphabet_move w alphabet s d room
        · rw [ite_eq_right room] at one
          cases one
    · simp [RandomAccessTape.IndexedProgram.tick, hq, hs] at one
  · simp [RandomAccessTape.IndexedProgram.tick, hq] at one

theorem initial_alphabet (bs : Bits) : Alphabet (initialWindow bs) := by
  intro i
  exact Roadmap45.IndexedWindow.L2Input.initial_cell_four bs i

/-- Recover all configurations in the inductive trace in order, without an
extra input to the numerical replay. Choices after index n are irrelevant. -/
theorem trace_positions {p : Program 3596} {n : Nat}
    {q last : Word} {w final : Window}
    (trace : LiveTrace p n q w last final) (inv : w.Invariant)
    (size : w.cells.size = 256) (alphabet : Alphabet w) :
    ∃ (states : Nat → Word) (windows : Nat → Window),
      states 0 = q ∧ windows 0 = w ∧ states n = last ∧ windows n = final ∧
      (∀ i ≤ n, (windows i).Invariant ∧ (windows i).cells.size = 256 ∧ Alphabet (windows i)) ∧
      ∀ i < n, RandomAccessTape.IndexedProgram.tick p (states i) (windows i) =
        .next (states (i+1)) (windows (i+1)) := by
  induction trace with
  | zero q w =>
    refine ⟨fun _ => q, fun _ => w, rfl, rfl, rfl, rfl, ?_, ?_⟩
    · intro i le
      exact ⟨inv,size,alphabet⟩
    · intro i impossible
      omega
  | @more n q q' last w w' final one tail ih =>
    obtain ⟨inv',size',alphabet'⟩ := live_preserves one inv size alphabet
    obtain ⟨qs,ws,startQ,startW,endQ,endW,valid,moves⟩ := ih inv' size' alphabet'
    let states : Nat → Word
      | 0 => q
      | i+1 => qs i
    let windows : Nat → Window
      | 0 => w
      | i+1 => ws i
    refine ⟨states,windows,rfl,rfl,endQ,endW,?_,?_⟩
    · intro i le
      cases i with
      | zero => exact ⟨inv,size,alphabet⟩
      | succ i => exact valid i (Nat.le_of_succ_le_succ le)
    · intro i lt
      cases i with
      | zero =>
        change RandomAccessTape.IndexedProgram.tick p q w = .next (qs 0) (ws 0)
        rw [startQ,startW]
        exact one
      | succ i =>
        exact moves i (Nat.lt_of_succ_lt_succ lt)

#print axioms live_preserves
#print axioms initial_alphabet
#print axioms trace_positions
end Roadmap45.IndexedWindow.L2
