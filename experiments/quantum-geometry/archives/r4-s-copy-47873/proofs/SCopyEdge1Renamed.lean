import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p2048 : Result := .inr ⟨60, ⟨31813088238472104456720156806444972337658831735804783284367742293, 84179839616554826118283814229⟩⟩
private def p4096 : Result := .inr ⟨75, ⟨113022800691467463290185854281901040101658064213333, 23694512398534484348335169410779135509620053⟩⟩

theorem edge1 : stages (checker.states+1) pages [11] p2048 = some p4096 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
