import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p190464 : Result := .inr ⟨80, ⟨47610758122752456187577207199635275480992990921975104466395202371501079710359719784932444393001729524850489636267775, 127⟩⟩
private def p192512 : Result := .inr ⟨141, ⟨22824771352909541894758, 2669932052596381923430526412971996850559114889174627123131425907338021947144887614047346994158181⟩⟩

theorem edge93 : stages (checker.states+1) pages [11] p190464 = some p192512 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
