import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p77824 : Result := .inr ⟨38, ⟨411174851531600285188659574664038029935, 7662444576959460908677940171034538839125661426402092373⟩⟩
def p79872 : Result := .inr ⟨38, ⟨139917209734258434660815647461678712285799412804619034297519514732886867924309, 22517900784261797⟩⟩

theorem edge38 : stages (checker.states+1) pages [11] p77824 = some p79872 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
