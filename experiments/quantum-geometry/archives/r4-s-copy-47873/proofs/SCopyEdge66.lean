import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p135168 : Result := .inr ⟨142, ⟨322982, 9946421726410958782835971083712747844238644254263667118886569983680736848436989506528869⟩⟩
def p137216 : Result := .inr ⟨103, ⟨147454926581866065984588223204092384754361412062876939918623716575638087701328472405, 292056180053⟩⟩

theorem edge66 : stages (checker.states+1) pages [11] p135168 = some p137216 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
