import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p71680 : Result := .inr ⟨60, ⟨1724590962102859402320405839390688389898071450, 1552843515118964148102885752727881016883285694873⟩⟩
private def p73728 : Result := .inr ⟨91, ⟨521225635967039199286796242916483058380458814496462754203429423896233, 5137928200140405821756758⟩⟩

theorem edge35 : stages (checker.states+1) pages [11] p71680 = some p73728 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
