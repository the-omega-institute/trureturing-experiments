import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p215040 : Result := .inr ⟨102, ⟨586877566249389387605628500585621469476028167551320348945787634083721118907404821845, 94777626878887297508073894506241292187855189⟩⟩
private def p217088 : Result := .inr ⟨141, ⟨7766891757792349680212535658038358308467895385862140840990037, 33699280254236415153824229912723295065271164303466215439644991575465⟩⟩

theorem edge105 : stages (checker.states+1) pages [11] p215040 = some p217088 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
