import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p165888 : Result := .inr ⟨73, ⟨485429232397515248635609225071498035610024175082693221242197, 730715415143871986322781063347570048263851956885⟩⟩
private def p167936 : Result := .inr ⟨141, ⟨8366570149558264102296226572369402602434195446056023161180986814065302, 425344715626456117005404435504315061589⟩⟩

theorem edge81 : stages (checker.states+1) pages [11] p165888 = some p167936 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
