import PrefixSnapshots

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalPrefixFirstBlock

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open TypedSKExecutableAcceptance (normalizingTarget)
open Roadmap45.RandomAccessTape (Window normalizing_initial_layout)
open Roadmap45.IndexedWindow.L2 (fixture initialWindow)

theorem start_state : (normalizingTarget.initial fixture).state = s000.state := by
  apply Fin.ext
  change (TypedSKSharedLoop.certificate.image TypedSKSharedLoop.original.start).val = 0
  rw [TypedSKSharedLoop.certificate.startZero]
  rfl

theorem start_tape : (normalizingTarget.initial fixture).tape = s000.tape := by
  have layout := normalizing_initial_layout fixture
  have eqLeft : (normalizingTarget.initial fixture).tape.left = s000.tape.left := layout.1
  have eqRight : (normalizingTarget.initial fixture).tape.right = s000.tape.right :=
    layout.2.trans (by rfl)
  cases e : (normalizingTarget.initial fixture).tape with
  | mk l r =>
    rw [e] at eqLeft eqRight
    exact congrArg₂ Tape.mk (show l = s000.tape.left from eqLeft) (show r = s000.tape.right from eqRight)

theorem start_window : initialWindow fixture = s000.window := by
  unfold initialWindow Snapshot.window
  rw [start_tape]
  rfl

theorem end_shape :
    s256.state.val = 90 ∧ s256.head = 136 ∧ s256.tape.left.length = 9 ∧ s256.tape.right.length = 49 :=
  ⟨rfl, rfl, rfl, rfl⟩

#print axioms start_state
#print axioms start_tape
#print axioms start_window
end Roadmap45.NormalPrefixFirstBlock
