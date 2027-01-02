import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p36864 : Result := .inr ⟨42, ⟨1329985836374, 2371411735155811019619934817299521054257994162436635910840178460891599228948080214⟩⟩
def p38912 : Result := .inr ⟨42, ⟨459764056749147079717494093056349146397134299768405, 6968952745373336173250154543933538756371797⟩⟩

theorem edge18 : stages (checker.states+1) pages [11] p36864 = some p38912 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
