import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p0 : Result := .inr ⟨0, ⟨1, 797265244350947020689549653160858237345884687518738359513652051452658557917691181880666⟩⟩
def p2048 : Result := .inr ⟨60, ⟨31813088238472104456720156806444972337658831735804783284367742293, 84179839616554826118283814229⟩⟩

theorem edge0 : stages (checker.states+1) pages [11] p0 = some p2048 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
