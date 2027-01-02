import Application

set_option autoImplicit false

namespace Roadmap45.SharedApplicationP1

open D5.S0.Computability.WordNetwork
open D5.S0.Computability.BinaryMachine.ControlQuotient
open D5.S0.Rewriting
open TypedSKCodec (encodeInput encodeResult)
open TypedSKExecutableAcceptance (checkingTarget normalizingTarget)
open TypedSKProofAcceptance (readRun replay_iff)
open private run_after_advances run_before_advances from D5.S0.Computability.WordNetwork.ResourceBounds
open private compact compact_fits original candidate certificate from D5.S0.Rewriting.TypedSKCheckNetwork

def checkerTape : Tape :=
  ⟨[3, 0], [2, 1, 1, 1, 1, 3, 3, 3, 3, 3, 3, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 2,
    1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 3, 3] ++ List.replicate 68 0⟩

def normalTape : Tape :=
  ⟨[3, 0], [2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2,
    1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 2, 1, 2, 1, 1, 2, 1, 1, 2, 1, 2,
    3, 3, 3, 3, 3, 0, 0, 0, 0, 0]⟩

def checkerEnd : Config := ⟨2833, checkerTape⟩
def normalEnd : Config := ⟨1275, normalTape⟩
def input := encodeInput Γ root

abbrev CheckerContinuation :=
  Advances checkingTarget.program 133424 (checkingTarget.initial input) checkerEnd

abbrev NormalContinuation :=
  Advances normalizingTarget.program 103492 (normalizingTarget.initial input) normalEnd

private theorem checker_row : checkingTarget.program.rom[2833][2] = .halt true := by
  change (compile compact compact_fits).rom[2833][2] = _
  simp only [compile, Vector.getElem_ofFn]
  have row : original.code (candidate.representative 2833) (.bit true) = .halt true := by
    have h : (match original.code (candidate.representative 2833) (.bit true) with
      | .halt b => b
      | .step .. => false) = true := by decide +kernel
    cases e : original.code (candidate.representative 2833) (.bit true) with
    | halt b => rw [e] at h; cases h; rfl
    | step => rw [e] at h; contradiction
  change (match (original.code (candidate.representative 2833) (.bit true)).mapState certificate.image with
    | .halt b => Instruction.halt b
    | .step s d q => Instruction.move (symbolCode s) (encodeDirection d) q) = _
  rw [row]
  rfl

private theorem compile_halt (m : Complexity.Machine) (fit : m.states+1 ≤ 4096)
    (q : Fin (m.states+1)) (s : Fin 4)
    (h : m.code q (symbolOfCode s) = .halt true) :
    (compile m fit).rom[q.val][s.val] = .halt true := by
  simp only [compile, Vector.getElem_ofFn]
  exact congrArg (fun cmd => match cmd with
    | Complexity.Instruction.halt b => Instruction.halt b
    | Complexity.Instruction.step s d q => Instruction.move (symbolCode s) (encodeDirection d) q) h

private theorem normal_row : normalizingTarget.program.rom[1275][2] = .halt true := by
  have repr : TypedSKSharedLoop.certificate.representative 1275 = ⟨15255, by decide +kernel⟩ := by
    apply Fin.ext
    decide +kernel
  have source : TypedSKSharedLoop.compact.code 1275 (symbolOfCode 2) = .halt true := by
    change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1275)
      (.bit true)).mapState TypedSKSharedLoop.certificate.image = _
    rw [repr]
    rfl
  exact compile_halt TypedSKSharedLoop.compact (by decide) 1275 2 source

private theorem halt_of_row {states : Nat} (program : Program states) (c : Config)
    (hq : c.state.val < states) (hs : c.tape.scan.val < 4)
    (row : program.rom[c.state.val][c.tape.scan.val] = .halt true) :
    tick program c = .halt true c.tape := by
  simp only [tick, dite_eq_left hq, dite_eq_left hs, row]

private theorem checker_halt : tick checkingTarget.program checkerEnd = .halt true checkerTape :=
  halt_of_row _ _ (by decide) (by decide) checker_row

private theorem normal_halt : tick normalizingTarget.program normalEnd = .halt true normalTape :=
  halt_of_row _ _ (by decide) (by decide) normal_row

private theorem read_of_output {states : Nat} (target : TypedSKProofAcceptance.Target states)
    (fuel : Nat) (bits out : TypedSKCodec.Bits) (tape : Tape)
    (halted : run target.program fuel (target.initial bits) = some (.inr (true,tape)))
    (decoded : (decodeTape tape).map (fun view => view.output) = some out) :
    readRun target fuel bits = .ok (true,out) := by
  rw [readRun, halted]
  change (match decodeTape tape with
    | none => Except.error TypedSKProofAcceptance.ReadError.unreadableTape
    | some view => Except.ok (true,view.output)) = Except.ok (true,out)
  cases h : decodeTape tape with
  | none => rw [h] at decoded; cases decoded
  | some view =>
    rw [h] at decoded
    have outEq : view.output = out := Option.some.inj decoded
    simp only [outEq]

theorem old_receipt_of_source_paths (checker : CheckerContinuation)
    (normal : NormalContinuation) : OldReceipt := by
  have checkerStops : run checkingTarget.program 133425 (checkingTarget.initial input) =
      some (.inr (true,checkerTape)) := by
    rw [show 133425 = 133424+1 by decide, run_after_advances checker 1, run, checker_halt]
  have normalStops : run normalizingTarget.program 103493 (normalizingTarget.initial input) =
      some (.inr (true,normalTape)) := by
    rw [show 103493 = 103492+1 by decide, run_after_advances normal 1, run, normal_halt]
  have acceptedChecker : readRun checkingTarget 133425 input =
      .ok (true, encodeResult (.accepted A)) :=
    read_of_output _ _ _ _ _ checkerStops (by decide +kernel)
  have acceptedNormal : readRun normalizingTarget 103493 input = .ok (true,input) :=
    read_of_output _ _ _ _ _ normalStops (by decide +kernel)
  refine ⟨(replay_iff checkingTarget normalizingTarget Γ root A witness).mpr
    ⟨acceptedChecker, acceptedNormal⟩, ?_, ?_⟩
  · intro k small
    have early : k ≤ 133424 := Nat.le_of_lt_succ small
    change readRun checkingTarget k input = .error .fuel
    rw [readRun, run_before_advances checker early]
    rfl
  · intro k small
    have early : k ≤ 103492 := Nat.le_of_lt_succ small
    change readRun normalizingTarget k input = .error .fuel
    rw [readRun, run_before_advances normal early]
    rfl

#print axioms checker_halt
#print axioms normal_halt
#print axioms old_receipt_of_source_paths

end Roadmap45.SharedApplicationP1
