import BoundedRepack
import ExactRightBounds

set_option autoImplicit false

namespace Roadmap45.R4RepackPhysical

open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open Nat.Partrec (Code)
open TypedSK (Term Ty)
open TypedSKProofAcceptance (Evidence)
open TypedSKProofEvidence (extract)
open TypedSKSixStateAcceptance (Request initial observation pack programWithEvaluator request_exact unpack)
open TypedSKSixStateEquivalence (firstBudget)
open BiTagSixStateUniversal (initialConfig readValue)
open Roadmap45.Discovery (fullRun originalRead positive)
open Roadmap45.Discovery.PublicProduction (wireOfExtract)
open Roadmap45.Discovery.Batch (cellLimit charge outputWidth receipt together verifierRun)
open Roadmap45.Discovery.Batch.InitialSizeAudit (common_rom romCells)
open D5.S0.Computability.WordNetwork.Q6After500.Peak953 (fullLoad)
open Roadmap45.ExactRightBounds (right_upper upperSucc)

abbrev verifierProgram : Code :=
  programWithEvaluator (TypedSKRunCode.compile TypedSKExecutableAcceptance.normalizingTarget)

def repackBits (width : Nat) : Nat :=
  8 * (2 * outputWidth width + width)

def rightCellUpper (width : Nat) : Nat :=
  upperSucc verifierProgram (2 ^ repackBits width - 2)

def totalCellUpper (width : Nat) : Nat :=
  romCells + rightCellUpper width

private theorem upperSucc_mono (p : Code) : Monotone (upperSucc p) := by
  intro a b ab
  have exp : (2 : Nat)^a ≤ 2^b := Nat.pow_le_pow_right (by decide) ab
  have constant := Nat.sub_le_sub_right (Nat.mul_le_mul_left 6 exp) 2
  have mx : max p.encodeCode.size (6 * 2^a - 2) ≤
      max p.encodeCode.size (6 * 2^b - 2) :=
    max_le_max (Nat.le_refl _) constant
  unfold upperSucc
  omega

private theorem unpack_zero : unpack 0 = none := by decide +kernel

private theorem loaded_bounds (width n : Nat) (r : Request)
    (parsed : unpack n = some r) (bits : n.size ≤ repackBits width) :
    0 < n ∧ (initial r).tape.left.length = romCells ∧
      (initial r).tape.right.length ≤ rightCellUpper width ∧
      (initial r).tape.size ≤ totalCellUpper width := by
  have same := (request_exact n r).mp parsed
  have pos : 0 < n := by
    by_contra zero
    have hn : n = 0 := by omega
    rw [hn, unpack_zero] at parsed
    cases parsed
  have below := Nat.size_le.mp bits
  have predLe : n - 1 ≤ 2 ^ repackBits width - 2 := by omega
  have start : initial r = initialConfig verifierProgram n := by
    rw [same]
    rfl
  have left : (initialConfig verifierProgram n).tape.left.length = romCells := by
    have left := (fullLoad verifierProgram n).1
    rw [common_rom] at left
    exact left
  have right : (initialConfig verifierProgram n).tape.right.length ≤ rightCellUpper width :=
    (right_upper verifierProgram n pos).trans (upperSucc_mono verifierProgram predLe)
  rw [start]
  refine ⟨pos,left,right,?_⟩
  rw [Tape.size,left]
  exact Nat.add_le_add_left right _

theorem positive_repack_load (width : Nat) (Γ : List Ty) (a : Ty)
    (fit : TypedSKGoalCodec.encode Γ a < 2^width)
    (payload : Term × Evidence) (found : extract Γ a = some payload) :
    let r := TypedSKProofWireBounds.request Γ a payload
    ∃ writes peak w s n v,
      receipt Γ a (charge Γ a) writes peak ∧
      charge Γ a ≤ together width ∧ peak ≤ cellLimit width ∧
      (wireOfExtract Γ a).size ≤ outputWidth width ∧
      fullRun positive (TypedSKGoalCodec.encode Γ a) w s ∧
      readValue s = some (wireOfExtract Γ a) ∧
      originalRead Γ a s = some n ∧ unpack n = some r ∧ n = pack r ∧
      n.size ≤ repackBits width ∧ 0 < n ∧
      (initial r).tape.left.length = romCells ∧
      (initial r).tape.right.length ≤ rightCellUpper width ∧
      (initial r).tape.size ≤ totalCellUpper width ∧
      verifierRun r v ∧ observation v = some (.ok ()) ∧
      charge Γ a = w + 1 + firstBudget r ∧
      writes = w + (firstBudget r - 1) ∧ peak = max s.size v.size := by
  obtain ⟨writes,peak,w,s,rec,scans,space,wire,trace,read,branch⟩ :=
    Roadmap45.R4ReadoutUnpack.bounded_repack width Γ a fit
  rw [found] at branch
  obtain ⟨n,v,fromTape,parsed,same,bits,verified,observed,ticks,used,peakEq⟩ := branch
  obtain ⟨pos,left,right,total⟩ := loaded_bounds width n _ parsed bits
  exact ⟨writes,peak,w,s,n,v,rec,scans,space,wire,trace,read,fromTape,parsed,same,bits,
    pos,left,right,total,verified,observed,ticks,used,peakEq⟩

#print axioms positive_repack_load
end Roadmap45.R4RepackPhysical
