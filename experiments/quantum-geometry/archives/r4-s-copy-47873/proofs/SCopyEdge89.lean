import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p182272 : Result := .inr ⟨163, ⟨83037169237, 44794026751732860347889403695147847508383597558395789304361182231357522394948950194289609859236766525781⟩⟩
private def p184320 : Result := .inr ⟨67, ⟨31067575004935289849717981304067339933579955654256902182098262, 766210647149900711828193416739642411960813030384244074⟩⟩

theorem edge89 : stages (checker.states+1) pages [11] p182272 = some p184320 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
