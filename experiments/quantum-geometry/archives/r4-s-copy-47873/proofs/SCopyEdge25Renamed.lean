import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p51200 : Result := .inr ⟨59, ⟨587324155109381275223629132249517632182443904462131954217401453112417765828775814485, 4563396949⟩⟩
private def p53248 : Result := .inr ⟨75, ⟨6206536181020192911911978358101, 437086592253403631812502798414026621248815979215234431464346965⟩⟩

theorem edge25 : stages (checker.states+1) pages [11] p51200 = some p53248 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
