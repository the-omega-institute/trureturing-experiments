import SCopyRequest

set_option autoImplicit false
set_option maxRecDepth 4096

namespace Roadmap45.R4SCopy.K2Capture

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open TypedSKCodec (decodeResult)
open TypedSKExecutableAcceptance (checkingTarget normalizingTarget accept)
open TypedSKProofAcceptance (readRun)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance (pack unpack request_exact)
open Roadmap45.R4SCopy
open Roadmap45.R4SCopy.Request

def capturedK2 : Tape :=
  ⟨[3, 0],
    [2, 1, 1, 1, 1, 3, 3, 3, 3, 3, 3, 1, 1, 1, 1, 2, 1, 2, 1, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 2, 3, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]⟩

def frozenRaw : Nat := 15095108021033576973458351797145086692052605751727771367945701512735543891660472522664868560833168160242166392186829742051735486709706128637231453324165633050243786552911277948438807756956079755597531432209029184482253549958278915050444780255197306936448360991538989798922489361062584796421932396025437552643882371382632948725213335083884201440454557

theorem k2_contents :
    capturedK2.left.length = 2 ∧ capturedK2.right.length = 297 ∧ capturedK2.size = 299 ∧
      (decodeTape capturedK2).map (·.output) = some desiredTypeFrame ∧
      ((decodeTape capturedK2).bind (fun t => decodeResult t.output)) = some (.accepted atom0) :=
  ⟨rfl, rfl, rfl, rfl, rfl⟩

theorem n2_contents :
    frozenRaw = pack request ∧ frozenRaw.size = 1160 ∧ unpack frozenRaw = some request := by
  have number : frozenRaw = pack request := by decide +kernel
  exact ⟨number, by decide +kernel, (request_exact _ _).mpr number⟩

/-- Compose the independently captured whole tapes using the original
bounded L3 interface. Both run equations remain explicit premises. -/
theorem combine_captured
    (check : run checkingTarget.program 1059362 initialChecker =
      some (.inr (true, capturedK2)))
    (norm : run normalizingTarget.program 5931550 (normalizingTarget.initial copyWord) =
      some (.inr (true, Captured.captured))) :
    accept request.context request.subject request.declared request.evidence = .ok () := by
  apply source_accepts
  · unfold readRun
    rw [show checkingTarget.initial copyWord = initialChecker from rfl, check]
    rfl
  · unfold readRun
    rw [norm]
    rfl

#print axioms k2_contents
#print axioms n2_contents
#print axioms combine_captured

end Roadmap45.R4SCopy.K2Capture
