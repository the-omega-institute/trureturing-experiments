import TerminalAcceptanceV2
import K2Cut

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open P4PreparedEliminationRoot (raw Γ root A)
open IndexedWindow (positive resultWire witness)
open IndexedWindow.K2Witness (FixedTrace endTape checkerPath)
open IndexedWindow.L2 (fixture LiveTrace initialWindow)
open NormalPathWitness (tailState0 tailWindow0 finalState finalWindow finalTape terminal_tape)
open TypedSKExecutableAcceptance (checkingTarget normalizingTarget)
open TypedSKProofAcceptance (readRun)
open TypedSKCodec (encodeInput encodeResult)

open IndexedWindow.K2Witness (afterFirst beforeLast)
open RandomAccessTape (IndexedAdvances)

abbrev CheckerMiddle : Prop :=
  IndexedAdvances checkingTarget.program 133422 1 afterFirst 2815 beforeLast

theorem acceptance_from_middle (check : CheckerMiddle) (norm : NormalPrefix) :
    positive.evaln GuardBounds.cap raw = some resultWire ∧
    TypedSKProofWire.decode Γ A resultWire = some (root, witness) ∧
    TypedSKExecutableAcceptance.accept Γ root A witness = .ok () := by
  exact accepted_from_traces (IndexedWindow.K2Witness.reduce check) norm

theorem first_halts (check : CheckerMiddle) (norm : NormalPrefix) :
    (∀ k ≤ 133424, run checkingTarget.program k (checkingTarget.initial (encodeInput Γ root)) = none) ∧
    (∀ k ≤ 103492, run normalizingTarget.program k (normalizingTarget.initial (encodeInput Γ root)) = none) ∧
    (∀ k, run checkingTarget.program (133425+k) (checkingTarget.initial (encodeInput Γ root)) =
      some (.inr (true,endTape))) ∧
    (∀ k, run normalizingTarget.program (103493+k) (normalizingTarget.initial (encodeInput Γ root)) =
      some (.inr (true,finalTape))) := by
  have first := IndexedWindow.K2Witness.physical (IndexedWindow.K2Witness.reduce check)
  have normal := NormalPathWitness.normal_path_of_prefix norm
  have second := IndexedWindow.L2.original_halt (by decide +kernel : fixture.length ≤ 58)
    normal.moves true normal.halt
  rw [← IndexedWindow.K2Witness.seed.1, ← show fixture = LoadedCap.bits by decide +kernel]
  have id : LoadedCap.bits = fixture := by decide +kernel
  have first' : (∀ k ≤ 133424, run checkingTarget.program k (checkingTarget.initial fixture) = none) ∧
    (∀ k, run checkingTarget.program (133425+k) (checkingTarget.initial fixture) = some (.inr (true,endTape))) := by
    rw [← id]
    exact first
  refine ⟨first'.1,second.1,first'.2,fun k => ?_⟩
  have result := (second.2 k).2.1
  rw [terminal_tape] at result
  exact result

#print axioms acceptance_from_middle
#print axioms first_halts
end Roadmap45.ReportRoute
