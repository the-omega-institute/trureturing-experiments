import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p28672 : Result := .inr ⟨35, ⟨436838624553922901310118903763243637061018965, 7307476593932591351201993018915588809080956081493⟩⟩
def p30720 : Result := .inr ⟨35, ⟨147341892095651407996498527672477718516186335548149013391589897406335426774414305621, 21474743637⟩⟩

theorem edge14 : stages (checker.states+1) pages [11] p28672 = some p30720 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
