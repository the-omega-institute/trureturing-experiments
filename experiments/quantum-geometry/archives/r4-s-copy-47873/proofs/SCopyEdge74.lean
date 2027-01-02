import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p151552 : Result := .inr ⟨136, ⟨28718489405345486059069980620813992780333084943974, 6360418872458353669725602372834136204681117670139238⟩⟩
def p153600 : Result := .inr ⟨72, ⟨6380845074956313985572626461189466, 215669124061989140483658879957684895278662481331802458743095529133397⟩⟩

theorem edge74 : stages (checker.states+1) pages [11] p151552 = some p153600 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
