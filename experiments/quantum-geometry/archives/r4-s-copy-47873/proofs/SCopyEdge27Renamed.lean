import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p55296 : Result := .inr ⟨101, ⟨6584463800933949630859688929880159398293, 478902786059966306792371260689658677445363528542627157⟩⟩
private def p57344 : Result := .inr ⟨36, ⟨23453161131033046917929301, 134799150552897289095422753305550810318792883351225465601000855655765⟩⟩

theorem edge27 : stages (checker.states+1) pages [11] p55296 = some p57344 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
