import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p112640 : Result := .inr ⟨92, ⟨1531744873210185052924235044181, 1748346369013614527250011193656106484994653790799648923908920917⟩⟩
private def p114688 : Result := .inr ⟨101, ⟨6578819772982425751687015552686726927701, 478902786059966306792371260689658677445353839150130773⟩⟩

theorem edge55 : stages (checker.states+1) pages [11] p112640 = some p114688 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
