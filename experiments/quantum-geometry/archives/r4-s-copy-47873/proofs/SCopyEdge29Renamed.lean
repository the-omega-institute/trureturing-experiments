import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p59392 : Result := .inr ⟨36, ⟨7980698358019530909938082230789298781922522744605613464629892773, 396139099926434492616076257941⟩⟩
private def p61440 : Result := .inr ⟨60, ⟨31922868732779019968941230646326125093065318755387538063261784725, 84179815631100408983662728873⟩⟩

theorem edge29 : stages (checker.states+1) pages [11] p59392 = some p61440 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
