import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p102400 : Result := .inr ⟨75, ⟨332216767829, 8062824505348376657079295872392689745202193139204110516555032938612077920028878501⟩⟩
def p104448 : Result := .inr ⟨101, ⟨121781897263387251727682003986944316453678625778330177525077, 25961372052778810908087173640448597⟩⟩

theorem edge50 : stages (checker.states+1) pages [11] p102400 = some p104448 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
