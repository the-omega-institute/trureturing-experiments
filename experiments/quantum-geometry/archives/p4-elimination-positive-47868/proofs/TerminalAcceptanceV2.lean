import CertifiedHandoff
import K2Bridge
import NormalTail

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

abbrev NormalPrefix := LiveTrace normalizingTarget.program 103488
  (normalizingTarget.initial fixture).state (initialWindow fixture) tailState0 tailWindow0

private theorem decoded_checker :
    (match decodeTape endTape with
     | none => Except.error TypedSKProofAcceptance.ReadError.unreadableTape
     | some t => Except.ok (true,t.output)) = .ok (true,encodeResult (.accepted A)) := by
  have observed : (decodeTape endTape).map (fun t => t.output) = some (encodeResult (.accepted A)) := by decide +kernel
  cases h : decodeTape endTape with
  | none => rw [h] at observed; contradiction
  | some t =>
    rw [h] at observed
    have eq : t.output = encodeResult (.accepted A) := Option.some.inj observed
    simp only [eq]

private theorem decoded_normal :
    (match decodeTape finalTape with
     | none => Except.error TypedSKProofAcceptance.ReadError.unreadableTape
     | some t => Except.ok (true,t.output)) = .ok (true,encodeInput Γ root) := by
  have observed : (decodeTape finalTape).map (fun t => t.output) = some (encodeInput Γ root) := by decide +kernel
  cases h : decodeTape finalTape with
  | none => rw [h] at observed; contradiction
  | some t =>
    rw [h] at observed
    have eq : t.output = encodeInput Γ root := Option.some.inj observed
    simp only [eq]

theorem accepted_from_traces (check : FixedTrace) (norm : NormalPrefix) :
    positive.evaln GuardBounds.cap raw = some resultWire ∧
    TypedSKProofWire.decode Γ A resultWire = some (root, witness) ∧
    TypedSKExecutableAcceptance.accept Γ root A witness = .ok () := by
  obtain ⟨_,_,checker,_⟩ := checkerPath check
  have normal := NormalPathWitness.normal_path_of_prefix norm
  have chk := (IndexedWindow.K2Witness.physical check).2 0
  have c : readRun checkingTarget 133425 (encodeInput Γ root) = .ok (true,encodeResult (.accepted A)) := by
    rw [← IndexedWindow.K2Witness.seed.1, readRun, chk]
    exact decoded_checker
  have run := (IndexedWindow.L2.original_halt (by decide +kernel : fixture.length ≤ 58)
    normal.moves true normal.halt).2 0
  have f : fixture = encodeInput Γ root := by decide +kernel
  have l : readRun normalizingTarget 103493 (encodeInput Γ root) = .ok (true,encodeInput Γ root) := by
    rw [← f, run.2.2, terminal_tape, f]
    exact decoded_normal
  exact ⟨fixed_positive_at_cap checker normal, (TypedSKProofWire.decode_exact _ _ _ _ _).mpr rfl,
    (TypedSKProofAcceptance.replay_iff checkingTarget normalizingTarget Γ root A witness).mpr ⟨c,l⟩⟩

#print axioms accepted_from_traces
end Roadmap45.ReportRoute
