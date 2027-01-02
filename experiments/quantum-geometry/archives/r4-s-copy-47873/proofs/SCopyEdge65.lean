import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p133120 : Result := .inr ⟨91, ⟨531468928884002772300768713385683971003042477742459893016837818504873, 5137928200140405821756758⟩⟩
private def p135168 : Result := .inr ⟨142, ⟨322982, 9946421726410958782835971083712747844238644254263667118886569983680736848436989506528869⟩⟩

theorem edge65 : stages (checker.states+1) pages [11] p133120 = some p135168 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
