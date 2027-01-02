import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p79872 : Result := .inr ⟨38, ⟨139917209734258434660815647461678712285799412804619034297519514732886867924309, 22517900784261797⟩⟩
private def p81920 : Result := .inr ⟨59, ⟨93509171296206876296435029, 28644906909919060414464183396861648650152407708461447969326193272426⟩⟩

theorem edge39 : stages (checker.states+1) pages [11] p79872 = some p81920 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
