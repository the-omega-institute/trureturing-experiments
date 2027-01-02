import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p10240 : Result := .inr ⟨42, ⟨8348561713830525385777266863072577124594196150818182250820646270048597, 377787685326602406308181⟩⟩
private def p12288 : Result := .inr ⟨59, ⟨1754209139236831259854302913697799686919378261, 1552843515119125129926254114599636746881860983125⟩⟩

theorem edge5 : stages (checker.states+1) pages [11] p10240 = some p12288 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
