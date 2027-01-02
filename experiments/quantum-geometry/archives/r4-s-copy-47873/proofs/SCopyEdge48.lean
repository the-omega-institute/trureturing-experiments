import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p98304 : Result := .inr ⟨43, ⟨452091559316456280907557020909428238264083589732761, 6968952745373336173250154543924999269734745⟩⟩
def p100352 : Result := .inr ⟨44, ⟨153840756965495452150105682551681763498359577511302665216944060088331855548556031777133999, 20479⟩⟩

theorem edge48 : stages (checker.states+1) pages [11] p98304 = some p100352 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
