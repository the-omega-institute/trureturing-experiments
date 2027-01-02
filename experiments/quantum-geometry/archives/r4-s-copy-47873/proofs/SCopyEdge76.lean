import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p155648 : Result := .inr ⟨141, ⟨36717022701064287947241605102151718961685222295890592109555940205560529825312369301, 368927731789948671317⟩⟩
def p157696 : Result := .inr ⟨78, ⟨28941532252334751410603950399247002795824235023853157, 2993010340429302729067408907705345374998542381569381⟩⟩

theorem edge76 : stages (checker.states+1) pages [11] p155648 = some p157696 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
