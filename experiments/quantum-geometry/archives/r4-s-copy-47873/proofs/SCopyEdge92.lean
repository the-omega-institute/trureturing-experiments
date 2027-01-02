import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p188416 : Result := .inr ⟨204, ⟨1724591054089509444564021741083590449780053606, 883380732157849456333551606054614089449490346699437683030882670745118310⟩⟩
def p190464 : Result := .inr ⟨80, ⟨47610758122752456187577207199635275480992990921975104466395202371501079710359719784932444393001729524850489636267775, 127⟩⟩

theorem edge92 : stages (checker.states+1) pages [11] p188416 = some p190464 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
