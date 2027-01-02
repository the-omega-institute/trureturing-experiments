import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p65536 : Result := .inr ⟨101, ⟨358097344270893930837, 8834197130634676738157625560632577905052404302838022779062274339097630037⟩⟩
def p67584 : Result := .inr ⟨46, ⟨24592091527088457143914124126613, 128554487755677498908446076684523401564400472893637176564815189⟩⟩

theorem edge32 : stages (checker.states+1) pages [11] p65536 = some p67584 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
