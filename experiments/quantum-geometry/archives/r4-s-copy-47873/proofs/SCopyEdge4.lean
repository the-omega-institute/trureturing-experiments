import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p8192 : Result := .inr ⟨42, ⟨24509555743527129379518629107033, 128554487769257339783552767905277562534631282882755708877117845⟩⟩
def p10240 : Result := .inr ⟨42, ⟨8348561713830525385777266863072577124594196150818182250820646270048597, 377787685326602406308181⟩⟩

theorem edge4 : stages (checker.states+1) pages [11] p8192 = some p10240 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
