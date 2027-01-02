import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p69632 : Result := .inr ⟨46, ⟨8366570115730881476481865803957223523136860964862918321857951025179225, 377787685324129574409557⟩⟩
def p71680 : Result := .inr ⟨60, ⟨1724590962102859402320405839390688389898071450, 1552843515118964148102885752727881016883285694873⟩⟩

theorem edge34 : stages (checker.states+1) pages [11] p69632 = some p71680 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
