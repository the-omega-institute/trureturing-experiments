import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p24576 : Result := .inr ⟨92, ⟨9615039840402161939712801670534049684744833917452392224808903332800875671182938951996758, 278527⟩⟩
def p26624 : Result := .inr ⟨35, ⟨1268074, 2486605431602739695709230126952543486283895005726364490927047874055218852638548074866010⟩⟩

theorem edge12 : stages (checker.states+1) pages [11] p24576 = some p26624 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
