import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p49152 : Result := .inr ⟨38, ⟨7585215983827262820435833427184684913135041908756215916981, 415381952844460974529394778247177557⟩⟩
def p51200 : Result := .inr ⟨59, ⟨587324155109381275223629132249517632182443904462131954217401453112417765828775814485, 4563396949⟩⟩

theorem edge24 : stages (checker.states+1) pages [11] p49152 = some p51200 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
