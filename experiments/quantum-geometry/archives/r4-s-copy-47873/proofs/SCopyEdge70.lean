import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p143360 : Result := .inr ⟨79, ⟨127696496741234019517170792060848737390235309059489294947483740757, 162251416286493923622974593013417⟩⟩
def p145408 : Result := .inr ⟨171, ⟨33797076355261736228681697294501325840370319592671630151793056513632857, 6189580246065235717625566549⟩⟩

theorem edge70 : stages (checker.states+1) pages [11] p143360 = some p145408 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
