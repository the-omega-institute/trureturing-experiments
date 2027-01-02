import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p147456 : Result := .inr ⟨103, ⟨1857852738421473436355849826160113933217502954247526745, 1516442030068585719159088011331940832964334933⟩⟩
def p149504 : Result := .inr ⟨204, ⟨5085542, 4171647561162664181292103835288110689447067076104043951762225369550240501888783881470771292902⟩⟩

theorem edge72 : stages (checker.states+1) pages [11] p147456 = some p149504 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
