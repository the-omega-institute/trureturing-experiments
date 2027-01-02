import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p163840 : Result := .inr ⟨141, ⟨421042824720218325530727595556929059247445, 131637813493110996899679856852426980334204678907286739802372073881⟩⟩
def p165888 : Result := .inr ⟨73, ⟨485429232397515248635609225071498035610024175082693221242197, 730715415143871986322781063347570048263851956885⟩⟩

theorem edge80 : stages (checker.states+1) pages [11] p163840 = some p165888 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
