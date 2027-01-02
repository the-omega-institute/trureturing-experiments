import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p137216 : Result := .inr ⟨103, ⟨147454926581866065984588223204092384754361412062876939918623716575638087701328472405, 292056180053⟩⟩
private def p139264 : Result := .inr ⟨72, ⟨5151637, 63654305798495598088431903369519882357223187331162423222827244178728893091040827723311718⟩⟩

theorem edge67 : stages (checker.states+1) pages [11] p137216 = some p139264 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
