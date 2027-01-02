import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p30720 : Result := .inr ⟨35, ⟨147341892095651407996498527672477718516186335548149013391589897406335426774414305621, 21474743637⟩⟩
private def p32768 : Result := .inr ⟨60, ⟨5154138, 528405266782511212598348735806275514356022980290512083041959875333889036584281613620566⟩⟩

theorem edge15 : stages (checker.states+1) pages [11] p30720 = some p32768 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
