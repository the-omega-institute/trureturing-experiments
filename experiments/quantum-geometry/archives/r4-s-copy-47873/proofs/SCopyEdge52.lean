import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p106496 : Result := .inr ⟨38, ⟨22669244025752086170, 141347154090154827810522008970121246480838468844803900294757710066743596379⟩⟩
def p108544 : Result := .inr ⟨39, ⟨7689040968068290582537412572426599536777539573905192490325, 415381952844460974529394778247177557⟩⟩

theorem edge52 : stages (checker.states+1) pages [11] p106496 = some p108544 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
