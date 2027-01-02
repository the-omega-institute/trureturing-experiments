import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p104448 : Result := .inr ⟨101, ⟨121781897263387251727682003986944316453678625778330177525077, 25961372052778810908087173640448597⟩⟩
private def p106496 : Result := .inr ⟨38, ⟨22669244025752086170, 141347154090154827810522008970121246480838468844803900294757710066743596379⟩⟩

theorem edge51 : stages (checker.states+1) pages [11] p104448 = some p106496 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
