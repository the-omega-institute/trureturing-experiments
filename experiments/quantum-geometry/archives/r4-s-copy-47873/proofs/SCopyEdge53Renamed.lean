import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p108544 : Result := .inr ⟨39, ⟨7689040968068290582537412572426599536777539573905192490325, 415381952844460974529394778247177557⟩⟩
private def p110592 : Result := .inr ⟨59, ⟨594436454415415104479207300170853042523571682702402571726796594451700793576915641685, 4563396949⟩⟩

theorem edge53 : stages (checker.states+1) pages [11] p108544 = some p110592 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
