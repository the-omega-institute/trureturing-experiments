import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p6144 : Result := .inr ⟨101, ⟨356637425925671445930, 8834197145573872988397951470273773043632596738037412356081373911480363605⟩⟩
private def p8192 : Result := .inr ⟨42, ⟨24509555743527129379518629107033, 128554487769257339783552767905277562534631282882755708877117845⟩⟩

theorem edge3 : stages (checker.states+1) pages [11] p6144 = some p8192 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
