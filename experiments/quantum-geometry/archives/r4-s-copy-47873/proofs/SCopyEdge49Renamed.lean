import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p100352 : Result := .inr ⟨44, ⟨153840756965495452150105682551681763498359577511302665216944060088331855548556031777133999, 20479⟩⟩
private def p102400 : Result := .inr ⟨75, ⟨332216767829, 8062824505348376657079295872392689745202193139204110516555032938612077920028878501⟩⟩

theorem edge49 : stages (checker.states+1) pages [11] p100352 = some p102400 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
