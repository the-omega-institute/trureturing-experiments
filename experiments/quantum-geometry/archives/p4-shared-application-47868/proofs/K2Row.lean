import SourceReceipt
import TraceSemantics
import WindowCapacity
import LoadedCap
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.K2Witness
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open TypedSKExecutableAcceptance (checkingTarget)
open Roadmap45.SharedApplicationP1 (A Γ root)
open TypedSKCodec (encodeResult encodeInput)
open RandomAccessTape (Window IndexedAdvances)
open LoadedCap (bits)
open private read_place from WindowLoad

open private compact compact_fits original candidate certificate from D5.S0.Rewriting.TypedSKCheckNetwork

theorem terminalRow : checkingTarget.program.rom[2833][2] = .halt true := by
  change (compile compact compact_fits).rom[2833][2] = _
  simp only [compile, Vector.getElem_ofFn]
  have row : original.code (candidate.representative 2833) (.bit true) = .halt true := by
    have h : (match original.code (candidate.representative 2833) (.bit true) with
        | .halt b => b
        | .step .. => false) = true := by decide +kernel
    cases e : original.code (candidate.representative 2833) (.bit true) with
    | halt b => rw [e] at h; simp only at h; rw [h]
    | step => rw [e] at h; contradiction
  change (match (original.code (candidate.representative 2833) (.bit true)).mapState certificate.image with
    | .halt b => Instruction.halt b
    | .step s d q => Instruction.move (symbolCode s) (encodeDirection d) q) = _
  rw [row]
  rfl

#print axioms terminalRow
end Roadmap45.IndexedWindow.K2Witness
