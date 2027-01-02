import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p20480 : Result := .inr ⟨38, ⟨139915448206730292654682857859959357903107596561561458611680354204968193468117, 22517900784261797⟩⟩
def p22528 : Result := .inr ⟨59, ⟨93490338701754580732319129, 28644906909919060415293499306475347362501609388976452902614327731814⟩⟩

theorem edge10 : stages (checker.states+1) pages [11] p20480 = some p22528 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
