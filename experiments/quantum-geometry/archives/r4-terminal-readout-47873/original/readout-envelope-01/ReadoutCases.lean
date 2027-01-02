import ReadoutWork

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

/--
Apply the original least bounds to the same search/verification run.
Only the first terminal decoder and the reversal of the right list are
counted. The resulting ordinary cell-visit budget is in addition to the
original machine scan count.
-/
theorem bounded_front (width : Nat) (Γ : List Ty) (a : Ty)
    (fit : TypedSKGoalCodec.encode Γ a < 2^width) :
    ∃ writes peak w s,
      receipt Γ a (charge Γ a) writes peak ∧ charge Γ a ≤ together width ∧
      peak ≤ cellLimit width ∧ (wireOfExtract Γ a).size ≤ outputWidth width ∧
      fullRun positive (TypedSKGoalCodec.encode Γ a) w s ∧
      readValue s = some (wireOfExtract Γ a) ∧
      match extract Γ a with
      | none => frontVisits s ≤ 2 * cellLimit width
      | some _ => ∃ v, observation v = some (.ok ()) ∧
          frontVisits s + frontVisits v ≤ 4 * cellLimit width := by
  obtain ⟨writes,peak,result,scans,fits,widthBound⟩ := receipt_exists width Γ a fit
  obtain ⟨w,s,path,read,front⟩ := receipt_front Γ a (charge Γ a) writes peak result
  refine ⟨writes,peak,w,s,result,scans,fits,widthBound,path,read,?_⟩
  cases look : extract Γ a with
  | none =>
    rw [look] at front
    omega
  | some pay =>
    rw [look] at front
    obtain ⟨v,obs,c⟩ := front
    exact ⟨v, obs, by omega⟩

#print axioms bounded_front
end Roadmap45.ReadoutWork
