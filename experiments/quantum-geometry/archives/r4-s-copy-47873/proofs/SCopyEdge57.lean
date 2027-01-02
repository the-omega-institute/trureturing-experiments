import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p116736 : Result := .inr ⟨35, ⟨23378783571005338270913877, 134799150552897289095422753305550810318792790264896297735936842028373⟩⟩
private def p118784 : Result := .inr ⟨35, ⟨7987124542597300411914372962267133206070902367825366407879939749, 396139099926434492616076257941⟩⟩

theorem edge57 : stages (checker.states+1) pages [11] p116736 = some p118784 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
