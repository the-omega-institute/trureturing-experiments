import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p75776 : Result := .inr ⟨101, ⟨19, 162962173565517148697984550235549660680005947461855922268928963443706541901011361218221659477⟩⟩
private def p77824 : Result := .inr ⟨38, ⟨411174851531600285188659574664038029935, 7662444576959460908677940171034538839125661426402092373⟩⟩

theorem edge37 : stages (checker.states+1) pages [11] p75776 = some p77824 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
