import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p18432 : Result := .inr ⟨38, ⟨411174527990091199426739560016350124373, 7662444576959461101769417035153574373968230095463470421⟩⟩
private def p20480 : Result := .inr ⟨38, ⟨139915448206730292654682857859959357903107596561561458611680354204968193468117, 22517900784261797⟩⟩

theorem edge9 : stages (checker.states+1) pages [11] p18432 = some p20480 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
