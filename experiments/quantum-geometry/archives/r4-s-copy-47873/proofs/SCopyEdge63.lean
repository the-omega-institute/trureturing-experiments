import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p129024 : Result := .inr ⟨46, ⟨8373943732907564853467189210623584998810286383631942683324289616554585, 377787685324129574409557⟩⟩
private def p131072 : Result := .inr ⟨60, ⟨1749004543446704015779655274236370334208317850, 1552843515118964148102885752727881016883285694873⟩⟩

theorem edge63 : stages (checker.states+1) pages [11] p129024 = some p131072 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
