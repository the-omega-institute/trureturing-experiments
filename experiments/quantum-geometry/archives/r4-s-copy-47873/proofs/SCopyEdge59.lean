import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p120832 : Result := .inr ⟨60, ⟨32334144545756244369215005839895113448223783119822931458249808533, 84179815631100408983662728873⟩⟩
private def p122880 : Result := .inr ⟨91, ⟨28352847474612822641360690212960895597012233856614, 94778046577085214117607772993645081596880230⟩⟩

theorem edge59 : stages (checker.states+1) pages [11] p120832 = some p122880 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
