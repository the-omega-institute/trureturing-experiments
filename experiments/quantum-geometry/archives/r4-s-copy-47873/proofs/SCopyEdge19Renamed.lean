import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p38912 : Result := .inr ⟨42, ⟨459764056749147079717494093056349146397134299768405, 6968952745373336173250154543933538756371797⟩⟩
private def p40960 : Result := .inr ⟨48, ⟨155827947438166100970704253380275606767703081471721357618729161356186640271306411035940271, 20479⟩⟩

theorem edge19 : stages (checker.states+1) pages [11] p38912 = some p40960 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
