import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p114688 : Result := .inr ⟨101, ⟨6578819772982425751687015552686726927701, 478902786059966306792371260689658677445353839150130773⟩⟩
def p116736 : Result := .inr ⟨35, ⟨23378783571005338270913877, 134799150552897289095422753305550810318792790264896297735936842028373⟩⟩

theorem edge56 : stages (checker.states+1) pages [11] p114688 = some p116736 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
