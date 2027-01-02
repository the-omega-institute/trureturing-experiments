import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p14336 : Result := .inr ⟨76, ⟨2118602475599995143018201418877426476431322751412763275536094963586389, 1284482050035105566923177⟩⟩
private def p16384 : Result := .inr ⟨101, ⟨19, 162962173565517214403610980983202773105135573658749740505165099835512019428634170933133006165⟩⟩

theorem edge7 : stages (checker.states+1) pages [11] p14336 = some p16384 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
