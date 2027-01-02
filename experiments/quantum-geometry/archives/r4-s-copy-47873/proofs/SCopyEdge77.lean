import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p157696 : Result := .inr ⟨78, ⟨28941532252334751410603950399247002795824235023853157, 2993010340429302729067408907705345374998542381569381⟩⟩
private def p159744 : Result := .inr ⟨141, ⟨6898478544862861727418637922795834713281223066, 125539601796256075103127834429607945778842774332092760824217⟩⟩

theorem edge77 : stages (checker.states+1) pages [11] p157696 = some p159744 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
