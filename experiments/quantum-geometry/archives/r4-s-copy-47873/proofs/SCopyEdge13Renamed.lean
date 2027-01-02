import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p26624 : Result := .inr ⟨35, ⟨1268074, 2486605431602739695709230126952543486283895005726364490927047874055218852638548074866010⟩⟩
private def p28672 : Result := .inr ⟨35, ⟨436838624553922901310118903763243637061018965, 7307476593932591351201993018915588809080956081493⟩⟩

theorem edge13 : stages (checker.states+1) pages [11] p26624 = some p28672 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
