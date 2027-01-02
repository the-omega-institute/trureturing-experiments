import CheckerContinuationComplete
import ContinuationTo103488
import SourceReceipt

set_option autoImplicit false
namespace Roadmap45.SharedApplicationP1
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open TypedSKExecutableAcceptance (checkingTarget normalizingTarget)
open RandomAccessTape (Window)
open IndexedWindow.K2Witness (seed exactTape)
open IndexedWindow.L2 (fixture)
open NormalPathWitness (live_append terminal_tail terminal_tape)
open private Roadmap45.IndexedWindow.L2.initial_facts
  Roadmap45.IndexedWindow.L2.LiveTrace.exact from L2Replay

theorem actual_checker_path : CheckerContinuation := by
  have trace := Roadmap45.CheckerContinuation.fullTrace
  have start := (IndexedWindow.initial_valid LoadedCap.bits (by decide +kernel)).1
  have actual := (trace.exact start).1
  have initial : (IndexedWindow.initialWindow LoadedCap.bits).toTape =
      (checkingTarget.initial LoadedCap.bits).tape :=
    Window.place_exact _ _ _ (by change 0 ≤ 128; decide) (by rw [seed.2.2.1]; decide +kernel)
  rw [initial,exactTape,seed.1] at actual
  exact actual

theorem actual_normal_path : NormalContinuation := by
  have trace := live_append NormalFullContinuation.actualPrefix103488 terminal_tail
  obtain ⟨start,cells,load⟩ := Roadmap45.IndexedWindow.L2.initial_facts fixture (by decide +kernel)
  have actual := (trace.exact start cells).2.1
  rw [load,terminal_tape] at actual
  exact actual

theorem actual_old_receipt : OldReceipt :=
  old_receipt_of_source_paths actual_checker_path actual_normal_path

#print axioms actual_checker_path
#print axioms actual_normal_path
#print axioms actual_old_receipt
end Roadmap45.SharedApplicationP1
