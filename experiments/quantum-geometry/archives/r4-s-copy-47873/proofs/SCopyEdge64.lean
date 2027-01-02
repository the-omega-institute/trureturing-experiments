import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p131072 : Result := .inr ⟨60, ⟨1749004543446704015779655274236370334208317850, 1552843515118964148102885752727881016883285694873⟩⟩
def p133120 : Result := .inr ⟨91, ⟨531468928884002772300768713385683971003042477742459893016837818504873, 5137928200140405821756758⟩⟩

theorem edge64 : stages (checker.states+1) pages [11] p131072 = some p133120 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
