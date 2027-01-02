import ReadoutPayloadCost
import FixedCost

set_option autoImplicit false
namespace Roadmap45.SharedApplicationP1

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S3.Quantum.Algebra.AffineWalsh
open Roadmap45.Discovery (positive fullRun originalRead)
open Roadmap45.Discovery.Batch (cellLimit verifierRun)
open Roadmap45.ReadoutWork (inspectWordTerminal inspectWord_by_peak)
open TypedSKSixStateAcceptance (observation unpack)
open BiTagSixStateUniversal (readValue)
open BiTagUniversalReduction (sourceLetters sourceControl)

private abbrev readLetters (s : Tape) : Nat :=
  (inspectWordTerminal sourceLetters (sourceControl + 2) s).1

/-- Use the same fixed search terminal tape and verifier terminal tape. The
count includes inspections through the original terminal letter payload. -/
theorem fixed_readout_budget :
    ∃ w s v,
      fullRun positive raw w s ∧
      readValue s = some wire ∧
      (originalRead Γ A s).bind unpack = some claim ∧
      verifierRun claim v ∧ observation v = some (.ok ()) ∧
      readLetters s + readLetters v ≤ 8 * max s.size v.size + 2 ∧
      readLetters s + readLetters v ≤ 8 * cellLimit 148 + 2 := by
  obtain ⟨w,s,v,path,_,read,_,same,verified,seen,_,_,fit,_⟩ := fixed_cost
  have hs := inspectWord_by_peak sourceLetters (sourceControl + 2) s
    (Nat.le_max_left s.size v.size)
  have hv := inspectWord_by_peak sourceLetters (sourceControl + 2) v
    (Nat.le_max_right s.size v.size)
  change readLetters s ≤ 4 * max s.size v.size + 1 at hs
  change readLetters v ≤ 4 * max s.size v.size + 1 at hv
  exact ⟨w,s,v,path,read,same,verified,seen,by omega,by omega⟩

#print axioms fixed_readout_budget
end Roadmap45.SharedApplicationP1
