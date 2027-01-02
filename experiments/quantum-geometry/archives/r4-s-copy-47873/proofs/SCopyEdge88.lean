import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p180224 : Result := .inr ⟨80, ⟨181660341554955982542228911816144711459965006480472361802361451449150908727910627518542857694063303117263706735, 2047⟩⟩
def p182272 : Result := .inr ⟨163, ⟨83037169237, 44794026751732860347889403695147847508383597558395789304361182231357522394948950194289609859236766525781⟩⟩

theorem edge88 : stages (checker.states+1) pages [11] p180224 = some p182272 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
