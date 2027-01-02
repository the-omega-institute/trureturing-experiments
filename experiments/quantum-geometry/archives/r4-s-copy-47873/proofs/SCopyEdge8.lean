import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p16384 : Result := .inr ⟨101, ⟨19, 162962173565517214403610980983202773105135573658749740505165099835512019428634170933133006165⟩⟩
def p18432 : Result := .inr ⟨38, ⟨411174527990091199426739560016350124373, 7662444576959461101769417035153574373968230095463470421⟩⟩

theorem edge8 : stages (checker.states+1) pages [11] p16384 = some p18432 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
