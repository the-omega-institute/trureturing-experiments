import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p161792 : Result := .inr ⟨67, ⟨31067597992772296830669479657193559178422807378527952852833622, 178397318150359374478841312094734951264195946⟩⟩
private def p163840 : Result := .inr ⟨141, ⟨421042824720218325530727595556929059247445, 131637813493110996899679856852426980334204678907286739802372073881⟩⟩

theorem edge79 : stages (checker.states+1) pages [11] p161792 = some p163840 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
