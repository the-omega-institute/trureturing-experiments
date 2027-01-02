import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p184320 : Result := .inr ⟨67, ⟨31067575004935289849717981304067339933579955654256902182098262, 766210647149900711828193416739642411960813030384244074⟩⟩
def p186368 : Result := .inr ⟨121, ⟨136636202187615206838841515813421288324917315124811154299325535898397152597, 1480900419982614023563654601822747642996053⟩⟩

theorem edge90 : stages (checker.states+1) pages [11] p184320 = some p186368 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
