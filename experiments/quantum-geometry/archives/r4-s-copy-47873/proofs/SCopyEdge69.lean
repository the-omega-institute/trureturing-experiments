import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p141312 : Result := .inr ⟨142, ⟨2380161789319719133454198697441259329120718757076303806121120035127366755706593781077, 1374362921301⟩⟩
private def p143360 : Result := .inr ⟨79, ⟨127696496741234019517170792060848737390235309059489294947483740757, 162251416286493923622974593013417⟩⟩

theorem edge69 : stages (checker.states+1) pages [11] p141312 = some p143360 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
