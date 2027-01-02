import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p57344 : Result := .inr ⟨36, ⟨23453161131033046917929301, 134799150552897289095422753305550810318792883351225465601000855655765⟩⟩
def p59392 : Result := .inr ⟨36, ⟨7980698358019530909938082230789298781922522744605613464629892773, 396139099926434492616076257941⟩⟩

theorem edge28 : stages (checker.states+1) pages [11] p57344 = some p59392 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
