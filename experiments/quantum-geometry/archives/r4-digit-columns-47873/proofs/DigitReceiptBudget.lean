import DigitBitBudget

set_option autoImplicit false

namespace Roadmap45.ReadoutWork

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S3.Quantum.Algebra.AffineWalsh
open BiTagTM0Ring (TapeLists)
open BiTagUniversalReduction (sourceLetters sourceNativeStates sourceControl)
open BiTagSixStateUniversal (readValue)
open TypedSK (Ty)
open TypedSKSixStateAcceptance (observation)
open TypedSKProofEvidence (extract)
open Roadmap45.Discovery (positive fullRun)
open Roadmap45.Discovery.PublicProduction (wireOfExtract)
open Roadmap45.Discovery.Batch (charge receipt together cellLimit receipt_exists outputWidth)

/-- Cost model for the original digit additions. The recovered native tape
and output value are constrained by the original decoding functions. -/
def digitReceipt (t : Tape) (value cols : Nat) : Prop :=
  ∃ (tag : Fin (sourceControl+2)) (letters : List (Fin sourceLetters))
    (c : BiTagClockwise.Config sourceLetters sourceControl) (native : TapeLists (Fin 1250)),
    BiTagTerminalReadout.decodeWords sourceLetters (sourceControl+2) t = some (tag,letters) ∧
    BiTagClockwise.decodeHalt ([],tag,letters) = some c ∧
    BiTagTM0Ring.decodeClockwise (g:=1250) (k:=sourceNativeStates) c = some native ∧
    BiTagUniversalNumbering.readNumbered native = some value ∧
    parseDigitColumns (numberDigits native) = some (value,cols)

theorem digitReceipt_exists (t : Tape) (value : Nat) (read : readValue t = some value) :
    ∃ cols, digitReceipt t value cols ∧ cols ≤ t.size * t.size := by
  obtain ⟨tag,letters,c,native,cols,fromWords,fromHalt,fromLoop,seen,work,cap⟩ :=
    readValue_digitColumns t value read
  have rle : t.right.length ≤ t.size := Nat.le_add_left _ _
  exact ⟨cols, ⟨tag,letters,c,native,fromWords,fromHalt,fromLoop,seen,work⟩,
    cap.trans (Nat.mul_le_mul rle rle)⟩

theorem receipt_digitColumns (Γ : List Ty) (a : Ty) (scans writes peak : Nat)
    (result : receipt Γ a scans writes peak) :
    ∃ w s cols,
      fullRun positive (TypedSKGoalCodec.encode Γ a) w s ∧
      readValue s = some (wireOfExtract Γ a) ∧ digitReceipt s (wireOfExtract Γ a) cols ∧
      match extract Γ a with
      | none => cols ≤ peak * peak
      | some _ =>
        ∃ v value verifierCols,
          observation v = some (.ok ()) ∧ readValue v = some value ∧
          digitReceipt v value verifierCols ∧ cols + verifierCols ≤ 2 * (peak * peak) := by
  obtain ⟨w,s,search,read,_,rest⟩ := result
  obtain ⟨cols,digits,cap⟩ := digitReceipt_exists s _ read
  refine ⟨w,s,cols,search,read,digits,?_⟩
  cases look : extract Γ a with
  | none =>
    rw [look] at rest
    obtain ⟨_,_,_,fit⟩ := rest
    simpa only [fit] using cap
  | some pay =>
    rw [look] at rest
    obtain ⟨v,_,_,observed,_,_,_,fit⟩ := rest
    have ps : s.size ≤ peak := by rw [fit]; exact Nat.le_max_left _ _
    have pv : v.size ≤ peak := by rw [fit]; exact Nat.le_max_right _ _
    have readVerifier : ∃ value, readValue v = some value := by
      have h := observed
      unfold observation at h
      cases decoded : readValue v with
      | none => simp [decoded] at h
      | some value => exact ⟨value,rfl⟩
    obtain ⟨value,vRead⟩ := readVerifier
    obtain ⟨vCols,vDigits,vCap⟩ := digitReceipt_exists v value vRead
    have costS := cap.trans (Nat.mul_le_mul ps ps)
    have costV := vCap.trans (Nat.mul_le_mul pv pv)
    exact ⟨v,value,vCols,observed,vRead,vDigits,by omega⟩

theorem bounded_digitColumns (width : Nat) (Γ : List Ty) (a : Ty)
    (fit : TypedSKGoalCodec.encode Γ a < 2^width) :
    ∃ scans writes peak w s cols,
      receipt Γ a scans writes peak ∧ scans ≤ together width ∧
      peak ≤ cellLimit width ∧ (wireOfExtract Γ a).size ≤ outputWidth width ∧
      fullRun positive (TypedSKGoalCodec.encode Γ a) w s ∧
      readValue s = some (wireOfExtract Γ a) ∧ digitReceipt s (wireOfExtract Γ a) cols ∧
      match extract Γ a with
      | none => cols ≤ cellLimit width * cellLimit width
      | some _ =>
        ∃ v value verifierCols,
          observation v = some (.ok ()) ∧ readValue v = some value ∧
          digitReceipt v value verifierCols ∧
          cols + verifierCols ≤ 2 * (cellLimit width * cellLimit width) := by
  obtain ⟨writes,peak,result,scans,fits,widthBound⟩ := receipt_exists width Γ a fit
  obtain ⟨w,s,cols,path,read,digits,reader⟩ := receipt_digitColumns Γ a (charge Γ a) writes peak result
  refine ⟨charge Γ a,writes,peak,w,s,cols,result,scans,fits,widthBound,path,read,digits,?_⟩
  have wider := Nat.mul_le_mul fits fits
  cases look : extract Γ a with
  | none =>
    rw [look] at reader
    exact reader.trans wider
  | some pay =>
    rw [look] at reader
    obtain ⟨v,value,vCols,obs,vRead,vDigits,cap⟩ := reader
    exact ⟨v,value,vCols,obs,vRead,vDigits,cap.trans (Nat.mul_le_mul_left 2 wider)⟩

#print axioms digitReceipt_exists
#print axioms receipt_digitColumns
#print axioms bounded_digitColumns

end Roadmap45.ReadoutWork
