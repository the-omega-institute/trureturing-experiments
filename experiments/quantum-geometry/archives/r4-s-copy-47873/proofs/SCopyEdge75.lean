import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p153600 : Result := .inr ⟨72, ⟨6380845074956313985572626461189466, 215669124061989140483658879957684895278662481331802458743095529133397⟩⟩
private def p155648 : Result := .inr ⟨141, ⟨36717022701064287947241605102151718961685222295890592109555940205560529825312369301, 368927731789948671317⟩⟩

theorem edge75 : stages (checker.states+1) pages [11] p153600 = some p155648 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
