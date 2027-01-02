import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p139264 : Result := .inr ⟨72, ⟨5151637, 63654305798495598088431903369519882357223187331162423222827244178728893091040827723311718⟩⟩
def p141312 : Result := .inr ⟨142, ⟨2380161789319719133454198697441259329120718757076303806121120035127366755706593781077, 1374362921301⟩⟩

theorem edge68 : stages (checker.states+1) pages [11] p139264 = some p141312 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
