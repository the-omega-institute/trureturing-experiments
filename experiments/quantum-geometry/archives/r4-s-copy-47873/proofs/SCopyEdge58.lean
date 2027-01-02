import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p118784 : Result := .inr ⟨35, ⟨7987124542597300411914372962267133206070902367825366407879939749, 396139099926434492616076257941⟩⟩
def p120832 : Result := .inr ⟨60, ⟨32334144545756244369215005839895113448223783119822931458249808533, 84179815631100408983662728873⟩⟩

theorem edge58 : stages (checker.states+1) pages [11] p118784 = some p120832 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
