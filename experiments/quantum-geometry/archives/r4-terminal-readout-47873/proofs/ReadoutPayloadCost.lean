import ReadoutParser

set_option autoImplicit false
namespace Roadmap45.ReadoutWork

open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open D5.S0.Rewriting
open TypedSK (Ty)
open TypedSKProofEvidence (extract)
open TypedSKSixStateAcceptance (observation)
open BiTagSixStateUniversal (readValue)
open Roadmap45.Discovery (positive fullRun)
open Roadmap45.Discovery.PublicProduction (wireOfExtract)
open Roadmap45.Discovery.Batch (charge receipt together cellLimit receipt_exists outputWidth)

theorem inspectWord_by_peak (q h : Nat) (t : Tape) {peak : Nat} (fits : t.size ≤ peak) :
    (inspectWordTerminal q h t).1 ≤ 4 * peak + 1 := by
  have h := inspectWordTerminal_le q h t
  unfold Tape.size at h fits
  omega

/-- At most two terminal tapes need their raw letters read.
The actual fixed alphabet parameters are arbitrary in this bound. -/
theorem receipt_payload (q h : Nat) (Γ : List Ty) (a : Ty) (scans writes peak : Nat)
    (result : receipt Γ a scans writes peak) :
    ∃ w s, fullRun positive (TypedSKGoalCodec.encode Γ a) w s ∧
      readValue s = some (wireOfExtract Γ a) ∧
      match extract Γ a with
      | none => (inspectWordTerminal q h s).1 ≤ 4 * peak + 1
      | some _ => ∃ v, observation v = some (.ok ()) ∧
          (inspectWordTerminal q h s).1 + (inspectWordTerminal q h v).1 ≤ 8 * peak + 2 := by
  obtain ⟨w,s,trace,read,_,rest⟩ := result
  refine ⟨w,s,trace,read,?_⟩
  cases look : extract Γ a with
  | none =>
    rw [look] at rest
    obtain ⟨_,_,_,fit⟩ := rest
    exact inspectWord_by_peak q h s (Nat.le_of_eq fit.symm)
  | some pay =>
    rw [look] at rest
    obtain ⟨v,_,_,observed,_,_,_,fit⟩ := rest
    have hs : s.size ≤ peak := by rw [fit]; exact Nat.le_max_left _ _
    have hv : v.size ≤ peak := by rw [fit]; exact Nat.le_max_right _ _
    have bs := inspectWord_by_peak q h s hs
    have bv := inspectWord_by_peak q h v hv
    exact ⟨v, observed, by omega⟩

theorem bounded_payload (q h width : Nat) (Γ : List Ty) (a : Ty)
    (fit : TypedSKGoalCodec.encode Γ a < 2^width) :
    ∃ writes peak w s,
      receipt Γ a (charge Γ a) writes peak ∧ charge Γ a ≤ together width ∧
      peak ≤ cellLimit width ∧ (wireOfExtract Γ a).size ≤ outputWidth width ∧
      fullRun positive (TypedSKGoalCodec.encode Γ a) w s ∧
      readValue s = some (wireOfExtract Γ a) ∧
      match extract Γ a with
      | none => (inspectWordTerminal q h s).1 ≤ 4 * cellLimit width + 1
      | some _ => ∃ v, observation v = some (.ok ()) ∧
          (inspectWordTerminal q h s).1 + (inspectWordTerminal q h v).1 ≤ 8 * cellLimit width + 2 := by
  obtain ⟨writes,peak,result,scans,fits,widthBound⟩ := receipt_exists width Γ a fit
  obtain ⟨w,s,path,read,payload⟩ := receipt_payload q h Γ a (charge Γ a) writes peak result
  refine ⟨writes,peak,w,s,result,scans,fits,widthBound,path,read,?_⟩
  cases look : extract Γ a with
  | none =>
    rw [look] at payload
    omega
  | some pay =>
    rw [look] at payload
    obtain ⟨v,obs,c⟩ := payload
    exact ⟨v, obs, by omega⟩

private def terminal : Tape :=
  encodeTape (BiTagTerminalReadout.terminalTape 2 3 1 [.blank, .sep] []
    ([⟨1, false⟩] : List (BiTagTerminalReadout.Letter 4)))

private def noHeader : Tape := encodeTape ⟨[], [.blank, .blank]⟩

private def badBlock : Tape :=
  encodeTape ⟨[], [Complexity.Symbol.bit false, .bit false, .bit false, .sep, .bit true].reverse⟩

example : inspectWordTerminal 4 2 terminal = (72, some (1, [1])) := by decide
example : inspectWordTerminal 4 2 noHeader = (6, none) := by decide
example : inspectWordTerminal 4 2 badBlock = (16, none) := by decide
example : inspectWordTerminal 4 2 ⟨[0, 4], [0, 1, 2, 2]⟩ = (2, none) := by decide
example : inspectWordTerminal 4 2 ⟨[0, 3], [0, 1, 4, 2]⟩ = (5, none) := by decide

#eval inspectWordTerminal 4 2 terminal
#eval inspectWordTerminal 4 2 noHeader
#eval inspectWordTerminal 4 2 badBlock
#print axioms receipt_payload
#print axioms bounded_payload

end Roadmap45.ReadoutWork
