import CompleteReadoutCost

set_option autoImplicit false

namespace Roadmap45.ReadoutWork

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S3.Quantum.Algebra.AffineWalsh
open BiTagTM0Ring (TapeLists)
open BiTagUniversalReduction (sourceLetters sourceControl sourceNativeStates)
open BiTagSixStateUniversal (readValue)
open TypedSK (Ty)
open TypedSKSixStateAcceptance (observation)
open TypedSKProofEvidence (extract)
open Roadmap45.Discovery (positive fullRun)
open Roadmap45.Discovery.PublicProduction (wireOfExtract)
open Roadmap45.Discovery.Batch (charge receipt together cellLimit receipt_exists outputWidth)

def readerBudget (t : Tape) (value units : Nat) : Prop :=
  ∃ (tag : Fin (sourceControl+2)) (letters : List (Fin sourceLetters))
    (c : BiTagClockwise.Config sourceLetters sourceControl) (native : TapeLists (Fin 1250)),
    BiTagTerminalReadout.decodeWords sourceLetters (sourceControl+2) t = some (tag, letters) ∧
    BiTagClockwise.decodeHalt ([], tag, letters) = some c ∧
    BiTagTM0Ring.decodeClockwise (g:=1250) (k:=sourceNativeStates) c = some native ∧
    BiTagUniversalNumbering.readNumbered native = some value ∧
    units = (inspectWordTerminal sourceLetters (sourceControl+2) t).1 +
      postLetterAllowance letters.length (native.right.length + 1) ∧
    value.size ≤ native.right.length + 1

theorem readValue_budget (t : Tape) (value : Nat) (read : readValue t = some value) :
    ∃ units, readerBudget t value units ∧ units ≤ 15 * t.size + 1 := by
  obtain ⟨tag,letters,c,native,decoded,halted,recovered,numbered,visits,width⟩ := readValue_allowance t value read
  refine ⟨_, ⟨tag,letters,c,native,decoded,halted,recovered,numbered,rfl,width⟩,?_⟩
  unfold Tape.size at visits ⊢
  omega

theorem receipt_readers (Γ : List Ty) (a : Ty) (scans writes peak : Nat)
    (result : receipt Γ a scans writes peak) :
    ∃ w s units,
      fullRun positive (TypedSKGoalCodec.encode Γ a) w s ∧
      readValue s = some (wireOfExtract Γ a) ∧ readerBudget s (wireOfExtract Γ a) units ∧
      match extract Γ a with
      | none => units ≤ 15 * peak + 1
      | some _ =>
        ∃ v value verifierUnits,
          observation v = some (.ok ()) ∧ readValue v = some value ∧
          readerBudget v value verifierUnits ∧ units + verifierUnits ≤ 30 * peak + 2 := by
  obtain ⟨w,s,search,read,_,rest⟩ := result
  obtain ⟨units,reader,cap⟩ := readValue_budget s _ read
  refine ⟨w,s,units,search,read,reader,?_⟩
  cases look : extract Γ a with
  | none =>
    rw [look] at rest
    obtain ⟨_,_,_,fit⟩ := rest
    simpa only [fit] using cap
  | some pay =>
    rw [look] at rest
    obtain ⟨v,_,_,observed,_,_,_,fit⟩ := rest
    have hs : s.size ≤ peak := by rw [fit]; exact Nat.le_max_left _ _
    have hv : v.size ≤ peak := by rw [fit]; exact Nat.le_max_right _ _
    have readVerifier : ∃ value, readValue v = some value := by
      have h := observed
      unfold observation at h
      cases decoded : readValue v with
      | none => simp [decoded] at h
      | some value => exact ⟨value,rfl⟩
    obtain ⟨value,vRead⟩ := readVerifier
    obtain ⟨verifierUnits,vReader,vCap⟩ := readValue_budget v value vRead
    exact ⟨v,value,verifierUnits,observed,vRead,vReader,by omega⟩

theorem bounded_readers (width : Nat) (Γ : List Ty) (a : Ty)
    (fit : TypedSKGoalCodec.encode Γ a < 2^width) :
    ∃ scans writes peak w s units,
      receipt Γ a scans writes peak ∧ scans ≤ together width ∧
      peak ≤ cellLimit width ∧ (wireOfExtract Γ a).size ≤ outputWidth width ∧
      fullRun positive (TypedSKGoalCodec.encode Γ a) w s ∧
      readValue s = some (wireOfExtract Γ a) ∧ readerBudget s (wireOfExtract Γ a) units ∧
      match extract Γ a with
      | none => units ≤ 15 * cellLimit width + 1
      | some _ =>
        ∃ v value verifierUnits,
          observation v = some (.ok ()) ∧ readValue v = some value ∧
          readerBudget v value verifierUnits ∧ units + verifierUnits ≤ 30 * cellLimit width + 2 := by
  obtain ⟨writes,peak,result,scans,fits,widthBound⟩ := receipt_exists width Γ a fit
  obtain ⟨w,s,units,path,read,budget,reader⟩ := receipt_readers Γ a (charge Γ a) writes peak result
  refine ⟨charge Γ a,writes,peak,w,s,units,result,scans,fits,widthBound,path,read,budget,?_⟩
  cases look : extract Γ a with
  | none =>
    rw [look] at reader
    omega
  | some pay =>
    rw [look] at reader
    obtain ⟨v,value,vUnits,obs,vRead,vBudget,cap⟩ := reader
    exact ⟨v,value,vUnits,obs,vRead,vBudget,by omega⟩

#print axioms readerBudget
#print axioms receipt_readers
#print axioms bounded_readers
end Roadmap45.ReadoutWork
