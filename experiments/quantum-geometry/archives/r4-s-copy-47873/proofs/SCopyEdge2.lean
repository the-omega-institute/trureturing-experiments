import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p4096 : Result := .inr ⟨75, ⟨113022800691467463290185854281901040101658064213333, 23694512398534484348335169410779135509620053⟩⟩
def p6144 : Result := .inr ⟨101, ⟨356637425925671445930, 8834197145573872988397951470273773043632596738037412356081373911480363605⟩⟩

theorem edge2 : stages (checker.states+1) pages [11] p4096 = some p6144 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
