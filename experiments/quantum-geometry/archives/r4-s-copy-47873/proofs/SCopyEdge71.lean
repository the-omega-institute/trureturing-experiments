import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p145408 : Result := .inr ⟨171, ⟨33797076355261736228681697294501325840370319592671630151793056513632857, 6189580246065235717625566549⟩⟩
private def p147456 : Result := .inr ⟨103, ⟨1857852738421473436355849826160113933217502954247526745, 1516442030068585719159088011331940832964334933⟩⟩

theorem edge71 : stages (checker.states+1) pages [11] p145408 = some p147456 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
