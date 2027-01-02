import SCopyCaptured
import D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateEquivalence
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option maxRecDepth 4096

namespace Roadmap45.R4SCopy.Request

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open TypedSKCodec (encodeResult decodeResult)
open TypedSKExecutableAcceptance (checkingTarget normalizingTarget accept)
open TypedSKProofAcceptance (readRun replay_iff)
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSKSixStateAcceptance (Request pack unpack request_exact table initial observation)
open TypedSKSixStateEquivalence (firstBudget first_budget_spec)
open private failureCode from D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance
open Roadmap45.R4SCopy

def request : Request := ⟨copyContext, copyTerm, atom0, ⟨1059362, 5931550, normal⟩⟩

def initialChecker : Config := checkingTarget.initial copyWord

def desiredTypeFrame := encodeResult (.accepted atom0)

theorem checker_entry :
    checkingTarget.program = TypedSKCheckNetwork.network ∧
      initialChecker = D5.S0.Computability.WordNetwork.initial TypedSKCheckNetwork.network copyWord :=
  ⟨rfl, rfl⟩

theorem checker_valid : initialChecker.Valid 4008 :=
  (D5.S0.Computability.WordNetwork.initial_valid checkingTarget.program copyWord).1

theorem initial_cells : initialChecker.tape.size = 144 :=
  (D5.S0.Computability.WordNetwork.initial_valid checkingTarget.program copyWord).2.trans source_shape.1

theorem expected_type_bits : desiredTypeFrame = [true,false,false,false,false] := rfl

theorem parse_request : unpack (pack request) = some request :=
  (request_exact _ _).mpr rfl

theorem source_accepts
    (checker : readRun checkingTarget 1059362 copyWord = .ok (true, desiredTypeFrame))
    (normalizer : readRun normalizingTarget 5931550 copyWord = .ok (true, finalWord)) :
    accept request.context request.subject request.declared request.evidence = .ok () :=
  (replay_iff checkingTarget normalizingTarget _ _ _ _).mpr ⟨checker, normalizer⟩

theorem outer_symbolic
    (accepted : accept request.context request.subject request.declared request.evidence = .ok ()) :
    (∀ fuel < firstBudget request, run table fuel (initial request) = none) ∧
    ∃ out, run table (firstBudget request) (initial request) = some (.inr (true, out)) ∧
      CircuitTick.circuitRun (firstBudget request) (initial request) = some (.inr (true, out)) ∧
      observation out = some (.ok ()) := by
  obtain ⟨before, out, atTable, atCircuit, decoded⟩ := first_budget_spec request
  exact ⟨before, out, atTable, atCircuit, decoded.trans (congrArg some accepted)⟩

theorem checker_cost (out : Tape)
    (short : run checkingTarget.program 1059361 initialChecker = none)
    (returned : run checkingTarget.program 1059362 initialChecker = some (.inr (true, out)))
    (terminalSize : out.size = 299) :
    ∃ pre, Advances checkingTarget.program 1059361 initialChecker pre ∧
      tick checkingTarget.program pre = .halt true out ∧ pre.tape = out ∧ pre.tape.size = 299 ∧
      (∀ fuel, run checkingTarget.program fuel initialChecker =
        if 1059362 ≤ fuel then some (.inr (true, out)) else none) ∧
      (∀ k mid, Advances checkingTarget.program k initialChecker mid → k ≤ 1059361 ∧ mid.tape.size ≤ 299) ∧
      out.size ≤ 1059505 := by
  obtain ⟨writes, pre, reaches, stop, profile, bound, peak⟩ :=
    ResourceBounds.halt_cost checkingTarget.program 1059362 initialChecker checker_valid true out returned
  have above : writes < 1059362 := by
    have h := profile 1059362
    rw [returned] at h
    by_contra no
    rw [ite_eq_right no] at h
    cases h
  have below : 1059361 ≤ writes := by
    have h := profile 1059361
    rw [short] at h
    by_contra! no
    rw [ite_eq_left no] at h
    cases h
  have exactWrites : writes = 1059361 := by omega
  subst writes
  have same := tick_valid checkingTarget.program pre (advances_valid reaches checker_valid).1
  rw [stop] at same
  change out = pre.tape at same
  refine ⟨pre, reaches, stop, same.symm, same ▸ terminalSize, ?_, ?_, ?_⟩
  · intro fuel
    have guard : 1059361 < fuel ↔ 1059362 ≤ fuel := by omega
    simpa only [guard] using profile fuel
  · intro k mid h
    simpa only [terminalSize] using peak k mid h
  · rw [initial_cells] at bound
    simpa only [Nat.reduceEqDiff, false_and, ite_false, Nat.reduceAdd] using bound

def resultCode (value : Except TypedSKProofAcceptance.Failure Unit) : Nat := failureCode value

#print axioms checker_cost
#print axioms parse_request
#print axioms outer_symbolic

end Roadmap45.R4SCopy.Request
