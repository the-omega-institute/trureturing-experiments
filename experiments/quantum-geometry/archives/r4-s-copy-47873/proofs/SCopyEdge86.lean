import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p176128 : Result := .inr ⟨105, ⟨4, 2555199765893904491373501350509163767927176807883324713933568616403514631960074315968456437279932106464547936923⟩⟩
def p178176 : Result := .inr ⟨204, ⟨2240605166848208395570319137419274712234853808297969410558420942776096028710229, 41536362411072331396173542918018474⟩⟩

theorem edge86 : stages (checker.states+1) pages [11] p176128 = some p178176 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
