import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p159744 : Result := .inr ⟨141, ⟨6898478544862861727418637922795834713281223066, 125539601796256075103127834429607945778842774332092760824217⟩⟩
def p161792 : Result := .inr ⟨67, ⟨31067597992772296830669479657193559178422807378527952852833622, 178397318150359374478841312094734951264195946⟩⟩

theorem edge78 : stages (checker.states+1) pages [11] p159744 = some p161792 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
