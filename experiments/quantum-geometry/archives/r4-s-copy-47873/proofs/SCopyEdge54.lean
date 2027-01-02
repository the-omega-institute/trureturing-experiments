import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p110592 : Result := .inr ⟨59, ⟨594436454415415104479207300170853042523571682702402571726796594451700793576915641685, 4563396949⟩⟩
def p112640 : Result := .inr ⟨92, ⟨1531744873210185052924235044181, 1748346369013614527250011193656106484994653790799648923908920917⟩⟩

theorem edge54 : stages (checker.states+1) pages [11] p110592 = some p112640 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
