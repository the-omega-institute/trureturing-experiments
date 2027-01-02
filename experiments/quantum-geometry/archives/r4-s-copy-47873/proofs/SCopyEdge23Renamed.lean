import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p47104 : Result := .inr ⟨38, ⟨22289886417679705685, 141347154090154827810522008970121247253183541278865022199110381200204977493⟩⟩
private def p49152 : Result := .inr ⟨38, ⟨7585215983827262820435833427184684913135041908756215916981, 415381952844460974529394778247177557⟩⟩

theorem edge23 : stages (checker.states+1) pages [11] p47104 = some p49152 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
