import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p32768 : Result := .inr ⟨60, ⟨5154138, 528405266782511212598348735806275514356022980290512083041959875333889036584281613620566⟩⟩
def p34816 : Result := .inr ⟨101, ⟨2267632184685828944222426942602256172313179155370651001543538320319942158013781, 1407368799016362⟩⟩

theorem edge16 : stages (checker.states+1) pages [11] p32768 = some p34816 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
