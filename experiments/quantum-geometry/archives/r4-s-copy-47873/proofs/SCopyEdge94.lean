import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p192512 : Result := .inr ⟨141, ⟨22824771352909541894758, 2669932052596381923430526412971996850559114889174627123131425907338021947144887614047346994158181⟩⟩
def p194560 : Result := .inr ⟨67, ⟨421042715424645803256653200223920354317653, 926291834603149151524410208816458695420621796633728746551666315477681290242457⟩⟩

theorem edge94 : stages (checker.states+1) pages [11] p192512 = some p194560 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
