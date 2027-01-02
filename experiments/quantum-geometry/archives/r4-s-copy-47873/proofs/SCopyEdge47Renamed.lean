import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p96256 : Result := .inr ⟨42, ⟨1328576621157, 2371411735155811019619934817245661698398266852918545512887613769455291454502622549⟩⟩
private def p98304 : Result := .inr ⟨43, ⟨452091559316456280907557020909428238264083589732761, 6968952745373336173250154543924999269734745⟩⟩

theorem edge47 : stages (checker.states+1) pages [11] p96256 = some p98304 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
