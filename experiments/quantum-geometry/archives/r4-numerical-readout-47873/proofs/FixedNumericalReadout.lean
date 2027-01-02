import ReadoutAllPayload
import FixedCost

set_option autoImplicit false

namespace Roadmap45.SharedApplicationP1

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S3.Quantum.Algebra.AffineWalsh
open Roadmap45.Discovery (positive fullRun originalRead)
open Roadmap45.Discovery.Batch (cellLimit verifierRun)
open Roadmap45.ReadoutWork (readerBudget readValue_budget)
open TypedSKSixStateAcceptance (observation unpack)
open BiTagSixStateUniversal (readValue)

/-- The two terminal numerical readers belong to the original fixed
application, using its positive output to start the successful verifier. -/
theorem fixed_numerical_readers :
    ∃ w s v searchUnits verifyUnits verifierValue,
      fullRun positive raw w s ∧
      readValue s = some wire ∧
      (originalRead Γ A s).bind unpack = some claim ∧
      verifierRun claim v ∧ observation v = some (.ok ()) ∧
      readValue v = some verifierValue ∧
      readerBudget s wire searchUnits ∧ readerBudget v verifierValue verifyUnits ∧
      searchUnits + verifyUnits ≤ 30 * max s.size v.size + 2 ∧
      searchUnits + verifyUnits ≤ 30 * cellLimit 148 + 2 := by
  obtain ⟨w,s,v,path,_,read,_,same,verified,seen,_,_,fit,_⟩ := fixed_cost
  have actualVerifier : ∃ n, readValue v = some n := by
    have h := seen
    unfold observation at h
    cases decoded : readValue v with
    | none => simp [decoded] at h
    | some n => exact ⟨n,rfl⟩
  obtain ⟨value,vread⟩ := actualVerifier
  obtain ⟨u,ub,up⟩ := readValue_budget s wire read
  obtain ⟨z,zb,zp⟩ := readValue_budget v value vread
  have hs := Nat.le_max_left s.size v.size
  have hv := Nat.le_max_right s.size v.size
  exact ⟨w,s,v,u,z,value,path,read,same,verified,seen,vread,ub,zb,by omega,by omega⟩

#print axioms fixed_numerical_readers
end Roadmap45.SharedApplicationP1
