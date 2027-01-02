import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p67584 : Result := .inr ⟨46, ⟨24592091527088457143914124126613, 128554487755677498908446076684523401564400472893637176564815189⟩⟩
private def p69632 : Result := .inr ⟨46, ⟨8366570115730881476481865803957223523136860964862918321857951025179225, 377787685324129574409557⟩⟩

theorem edge33 : stages (checker.states+1) pages [11] p67584 = some p69632 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
