import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p149504 : Result := .inr ⟨204, ⟨5085542, 4171647561162664181292103835288110689447067076104043951762225369550240501888783881470771292902⟩⟩
private def p151552 : Result := .inr ⟨136, ⟨28718489405345486059069980620813992780333084943974, 6360418872458353669725602372834136204681117670139238⟩⟩

theorem edge73 : stages (checker.states+1) pages [11] p149504 = some p151552 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
