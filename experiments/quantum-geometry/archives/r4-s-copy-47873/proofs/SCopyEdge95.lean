import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p194560 : Result := .inr ⟨67, ⟨421042715424645803256653200223920354317653, 926291834603149151524410208816458695420621796633728746551666315477681290242457⟩⟩
private def p196608 : Result := .inr ⟨102, ⟨93490263388405457891255897, 35460520157652781916467154419831318450140258638042553056224837368888136066675794485864887052186⟩⟩

theorem edge95 : stages (checker.states+1) pages [11] p194560 = some p196608 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
