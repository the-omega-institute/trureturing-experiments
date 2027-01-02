import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p178176 : Result := .inr ⟨204, ⟨2240605166848208395570319137419274712234853808297969410558420942776096028710229, 41536362411072331396173542918018474⟩⟩
private def p180224 : Result := .inr ⟨80, ⟨181660341554955982542228911816144711459965006480472361802361451449150908727910627518542857694063303117263706735, 2047⟩⟩

theorem edge87 : stages (checker.states+1) pages [11] p178176 = some p180224 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
