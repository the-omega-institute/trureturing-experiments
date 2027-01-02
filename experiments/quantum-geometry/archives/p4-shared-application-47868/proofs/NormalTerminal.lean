import L2Replay
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.NormalPathWitness

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.P4Radix
open D5.S0.Rewriting.TypedSKExecutableAcceptance (normalizingTarget)
open Roadmap45.RandomAccessTape (Window)
open private read_place from WindowLoad

def finalState : Word := 1275

/-- Both original explicit sides are in nearest-first order. -/
def finalTape : Tape :=
  ⟨[3, 0], [2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 2, 1, 2, 1, 1, 2, 1, 1, 2, 1, 2, 3, 3, 3, 3, 3, 0, 0, 0, 0, 0]⟩

def finalWindow : Window := Window.place finalTape 256 129

theorem terminal_shape :
    finalWindow.pos = 129 ∧ finalWindow.leftLen = 2 ∧ finalWindow.rightLen = 60 ∧
      finalWindow.cells.size = 256 := by
  exact ⟨rfl, rfl, rfl, by simp [finalWindow, Window.place]⟩

theorem terminal_tape : finalWindow.toTape = finalTape :=
  Window.place_exact _ _ _ (by decide +kernel) (by decide +kernel)

theorem terminal_invariant : finalWindow.Invariant :=
  Window.place_invariant _ _ _ (by decide +kernel) (by decide +kernel)


theorem relative_read (i : Nat) (h : i < 60) :
    finalWindow.read (finalWindow.pos+i) = finalTape.right[i]?.getD 0 := by
  change (Window.place finalTape 256 129).read (129+i) = _
  rw [read_place finalTape 256 129 (129+i) (by omega)]
  simp only [show ¬ 129+i < 129 by omega, ite_false, Nat.add_sub_cancel_left]

theorem scanned : finalWindow.scan = 2 := by
  rw [Window.scan, terminal_shape.2.2.1, ite_eq_right (by decide : (60 : Nat) ≠ 0)]
  have h := relative_read 0 (by decide)
  rw [Nat.add_zero] at h
  rw [h]
  decide +kernel


end Roadmap45.NormalPathWitness
