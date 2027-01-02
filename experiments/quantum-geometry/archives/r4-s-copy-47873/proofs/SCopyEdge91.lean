import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p186368 : Result := .inr ⟨121, ⟨136636202187615206838841515813421288324917315124811154299325535898397152597, 1480900419982614023563654601822747642996053⟩⟩
private def p188416 : Result := .inr ⟨204, ⟨1724591054089509444564021741083590449780053606, 883380732157849456333551606054614089449490346699437683030882670745118310⟩⟩

theorem edge91 : stages (checker.states+1) pages [11] p186368 = some p188416 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
